// Dense host-to-host GEMM and nonunit triangular solves through cuBLAS and rocBLAS.
#include "nf_gpu_runtime.hpp"
#include "nf_solver_checks.hpp"
#include "nf_complex_host.hpp"

namespace nfvendor {
namespace {
using namespace gpu;
// Each operation owns its handle, bounded workspace and device buffers. Both
// BLAS APIs have these typed signatures. CUDA op N is 0, rocBLAS op N is 111.
template<class T> using GemmFn = Status (NF_GPU_CALL *)(Handle,int,int,int,int,int,
        const T*,const T*,int,const T*,int,const T*,T*,int);
template<class T> using TrsmFn = Status (NF_GPU_CALL *)(Handle,int,int,int,int,int,int,
        const T*,const T*,int,T*,int);
using NewHandle = Status (NF_GPU_CALL *)(Handle*);
using DropHandle = Status (NF_GPU_CALL *)(Handle);
using SetMode = Status (NF_GPU_CALL *)(Handle,int);
using SetWorkspace = Status (NF_GPU_CALL *)(Handle,void*,std::size_t);

struct Blas {
    NewHandle create=nullptr;
    DropHandle destroy=nullptr;
    SetMode math=nullptr, atomics=nullptr;
    SetWorkspace workspace=nullptr;
    GemmFn<float> single=nullptr;
    GemmFn<double> dbl=nullptr;
    GemmFn<Pair<float>> cgemm=nullptr;
    GemmFn<Pair<double>> zgemm=nullptr;
    TrsmFn<float> strsm=nullptr;
    TrsmFn<double> dtrsm=nullptr;
    bool trsm_ready() const { return strsm && dtrsm; }
    bool ready() const { return create && destroy && single && dbl && atomics && workspace; }
};

struct ScopedBlas {
    Blas& blas;
    Handle value=nullptr;
    explicit ScopedBlas(Blas& b):blas(b) { check(blas.create(&value),"create BLAS handle"); }
    ~ScopedBlas() { if(value) blas.destroy(value); }
};

template<class T,class Shape>
void product(GemmFn<T> gemm, Handle handle, int noTrans, const Shape& j, const void* a,
             const void* b, void* c) {
    const int m=static_cast<int>(j.m), n=static_cast<int>(j.n), k=static_cast<int>(j.k);
    const T one=T(1), zero=T(0);
    // C(m,n) = A(m,k) * B(k,n). lda, ldb and ldc are element counts.
    check(gemm(handle,noTrans,noTrans,m,n,k,&one,static_cast<const T*>(a),m,
               static_cast<const T*>(b),k,&zero,static_cast<T*>(c),m),"vendor GEMM");
}

template<class Api, class F>
void with_blas(Api& api,int ordinal,long double inputs,double budgetBytes,int mathMode,F action) {
    typename Api::Scope selectedContext(api,ordinal);
    // Pin the workspace size for both engines. An implementation that needs
    // more workspace may fail this call and fall back to its CPU reference.
    // Check free memory again after the vendor handle has created its state.
    const std::size_t work=4U*1024U*1024U;
    const long double peak=inputs+work;
    std::size_t freeBefore=0,freeNow=0,total=0;
    check(api.memory(&freeBefore,&total),"get current device memory");
    if(!total || freeBefore>total || peak>freeBefore || !(peak<=budgetBytes))
        throw std::runtime_error("Vendor operands and explicit workspace exceed live capacity");
    Buffer<Api> workspace(api,work);
    ScopedBlas handle(api.blas);
    check(api.blas.workspace(handle.value,workspace.pointer(),work),"set bounded vendor workspace");
    check(api.memory(&freeNow,&total),"measure post-handle device memory");
    const long double consumed=freeBefore>freeNow?static_cast<long double>(freeBefore-freeNow):0;
    if(!total || freeNow>total || inputs>freeNow || inputs+std::max(consumed,static_cast<long double>(work))>budgetBytes)
        throw std::runtime_error("Insufficient memory after creating vendor handle");
    if(api.blas.math) check(api.blas.math(handle.value,mathMode),"set vendor precision mode");
    check(api.blas.atomics(handle.value,0),"disable atomic accumulation");
    action(handle.value);
}

template<class Api>
void multiply(Api& api,int ordinal,const Gemm& j,int noTrans,int mathMode) {
    if (!j.a || !j.b || !j.c || (j.precision!=Precision::single && j.precision!=Precision::dbl))
        throw std::runtime_error("Unsupported empty buffer or precision");
    const std::size_t width=j.precision==Precision::single ? sizeof(float):sizeof(double);
    const auto na=matrix_bytes(j.m,j.k,width),nb=matrix_bytes(j.k,j.n,width),nc=matrix_bytes(j.m,j.n,width);
    with_blas(api,ordinal,static_cast<long double>(na)+nb+nc,j.budgetBytes,mathMode,[&](Handle handle) {
        Buffer<Api> a(api,na), b(api,nb), c(api,nc);
        check(api.upload(a.value,j.a,na),"upload A");
        check(api.upload(b.value,j.b,nb),"upload B");
        if(j.precision==Precision::single)
            product(api.blas.single,handle,noTrans,j,a.pointer(),b.pointer(),c.pointer());
        else
            product(api.blas.dbl,handle,noTrans,j,a.pointer(),b.pointer(),c.pointer());
        // A fresh handle executes on the current device's default stream. The
        // blocking copy on that stream completes GEMM and reports async errors.
        check(api.download(j.c,c.value,nc),"download C");
    });
}

// The BLAS complex functions accept arrays of interleaved scalar pairs.
// Reuse one staging allocation for both host uploads and the synchronized
// readback. A real operand contributes an imaginary part of zero.
template<class Api,class T>
void complex_product(Api& api,int idx,const ComplexGemm& j,GemmFn<Pair<T>> fn,int noTrans,int mode) {
    if(!fn || !j.ar || !j.br || !j.cr || !j.ci)
        throw std::runtime_error("Complex GEMM unavailable for this signature");
    const auto width=sizeof(Pair<T>);
    const auto na=matrix_bytes(j.m,j.k,width),nb=matrix_bytes(j.k,j.n,width),nc=matrix_bytes(j.m,j.n,width);
    with_blas(api,idx,static_cast<long double>(na)+nb+nc,j.budgetBytes,mode,[&](Handle handle) {
        Buffer<Api> a(api,na),b(api,nb),c(api,nc);
        std::vector<Pair<T>> staging(std::max({na,nb,nc})/width);
        pack_planes(j.ar,j.ai,staging.data(),na/width);
        check(api.upload(a.value,staging.data(),na),"upload complex left matrix");
        pack_planes(j.br,j.bi,staging.data(),nb/width);
        check(api.upload(b.value,staging.data(),nb),"upload complex right matrix");
        product(fn,handle,noTrans,j,a.pointer(),b.pointer(),c.pointer());
        check(api.download(staging.data(),c.value,nc),"read complex matrix product");
        unpack_planes(staging.data(),j.cr,j.ci,nc/width,T(1));
    });
}
template<class Api> void complex_multiply(Api& api,int idx,const ComplexGemm& j,int noTrans,int mode) {
    if(j.precision==Precision::single) complex_product(api,idx,j,api.blas.cgemm,noTrans,mode);
    else if(j.precision==Precision::dbl) complex_product(api,idx,j,api.blas.zgemm,noTrans,mode);
    else throw std::invalid_argument("Unsupported complex GEMM precision");
}

// Both vendors implement their left solve in place on B. MATLAB inputs remain
// owned by the caller. Copying the result back into C preserves that contract.
template<class T, class Api>
void triangular_solve(Api& api,int ordinal,const Trsm& j,TrsmFn<T> fn,bool cuda,int mathMode) {
    const auto na=matrix_bytes(j.n,j.n,sizeof(T)),nb=matrix_bytes(j.n,j.nrhs,sizeof(T));
    if(!fn || !j.a || !j.b || !j.c) throw std::runtime_error("Unsupported triangular solve");
    check_trsm_diagonal<T>(j);
    with_blas(api,ordinal,static_cast<long double>(na)+nb,j.budgetBytes,mathMode,[&](Handle handle) {
        Buffer<Api> factor(api,na),rhs(api,nb);
        check(api.upload(factor.value,j.a,na),"upload triangular factor");
        check(api.upload(rhs.value,j.b,nb),"upload right-hand side");
        const T one=T(1);
        const int n=static_cast<int>(j.n),nrhs=static_cast<int>(j.nrhs);
        const int side=cuda?0:141, uplo=cuda?(j.lower?0:1):(j.lower?122:121);
        const int trans=cuda?0:111,diag=cuda?0:131;
        check(fn(handle,side,uplo,trans,diag,n,nrhs,&one,static_cast<const T*>(factor.pointer()),
                 n,static_cast<T*>(rhs.pointer()),n),"vendor triangular solve");
        check(api.download(j.c,rhs.value,nb),"download triangular solution");
    });
}

#if defined(_WIN32)
const std::initializer_list<const char*> cudaBlasImages={"cublas64_13.dll","cublas64_12.dll","cublas64_11.dll","cublas64_10.dll"};
#else
const std::initializer_list<const char*> cudaBlasImages={"libcublas.so.13","libcublas.so.12","libcublas.so.11","libcublas.so.10","libcublas.so"};
#endif

struct CudaBlas : Cuda {
    Status (NF_GPU_CALL *property)(int,int*)=lib.get<decltype(property)>("cublasGetProperty");
    Blas blas;
    int major=0;
    CudaBlas():Cuda(cudaBlasImages) {
        blas.workspace=lib.get<SetWorkspace>("cublasSetWorkspace_v2");
        if(!blas.workspace) blas.workspace=lib.get<SetWorkspace>("cublasSetWorkspace");
        blas.create=lib.get<NewHandle>("cublasCreate_v2"); blas.destroy=lib.get<DropHandle>("cublasDestroy_v2");
        blas.math=lib.get<SetMode>("cublasSetMathMode"); blas.atomics=lib.get<SetMode>("cublasSetAtomicsMode");
        blas.strsm=lib.get<TrsmFn<float>>("cublasStrsm_v2"); blas.dtrsm=lib.get<TrsmFn<double>>("cublasDtrsm_v2");
        blas.cgemm=lib.get<GemmFn<Pair<float>>>("cublasCgemm_v2");
        blas.zgemm=lib.get<GemmFn<Pair<double>>>("cublasZgemm_v2");
        blas.single=lib.get<GemmFn<float>>("cublasSgemm_v2"); blas.dbl=lib.get<GemmFn<double>>("cublasDgemm_v2");
    }
    std::string fingerprint() {
        int minor=0,patch=0;
        if(!ready() || !property || !blas.ready() || property(0,&major) || property(1,&minor) || property(2,&patch) ||
           major<1 || (major>=11 && !blas.math)) return {};
        return "cuBLAS "+std::to_string(major)+"."+std::to_string(minor)+"."+std::to_string(patch)+"|"+lib.identity("cublasSgemm_v2");
    }
};
struct HipBlas : Hip {
    Status (NF_GPU_CALL *versionText)(char*,std::size_t)=lib.get<decltype(versionText)>("rocblas_get_version_string");
    Blas blas;
    HipBlas():Hip({
#ifdef _WIN32
        "rocblas.dll"
#else
        "librocblas.so.5","librocblas.so.4","librocblas.so.3","librocblas.so"
#endif
    }) {
        blas.workspace=lib.get<SetWorkspace>("rocblas_set_workspace");
        blas.create=lib.get<NewHandle>("rocblas_create_handle"); blas.destroy=lib.get<DropHandle>("rocblas_destroy_handle");
        blas.math=lib.get<SetMode>("rocblas_set_math_mode"); blas.atomics=lib.get<SetMode>("rocblas_set_atomics_mode");
        blas.strsm=lib.get<TrsmFn<float>>("rocblas_strsm"); blas.dtrsm=lib.get<TrsmFn<double>>("rocblas_dtrsm");
        blas.cgemm=lib.get<GemmFn<Pair<float>>>("rocblas_cgemm");
        blas.zgemm=lib.get<GemmFn<Pair<double>>>("rocblas_zgemm");
        blas.single=lib.get<GemmFn<float>>("rocblas_sgemm"); blas.dbl=lib.get<GemmFn<double>>("rocblas_dgemm");
    }
    std::string fingerprint() const {
        char v[128]={};
        if(!ready() || !versionText || !blas.ready() || !blas.math || versionText(v,sizeof(v)-1) || !*v) return {};
        return "rocBLAS "+std::string(v)+"|"+lib.identity("rocblas_sgemm");
    }
};
}
std::vector<Device> cuda_devices() {
    if(!provider_allowed("cublas")) return {};
    CudaBlas api;
    auto rows=observed(api,cuda_cards(api,"cublas",api.fingerprint()));
    for(auto& d:rows) {d.trsm=api.blas.trsm_ready(); d.cgemm=api.blas.cgemm && api.blas.zgemm;}
    return rows;
}
void cuda_gemm(const std::string& id,const Gemm& j) {
    if(!provider_allowed("cublas")) throw std::runtime_error("CUDA allocation is unavailable");
    CudaBlas api;
    int idx=selected(cuda_cards(api,"cublas",api.fingerprint()),id,j.precision);
    multiply(api,idx,j,0,api.major>=11?2:0); // CUBLAS_PEDANTIC_MATH (CUDA 11+); CUDA 10 has no TF32.
}
std::vector<Device> hip_devices() {
    if(!provider_allowed("rocblas")) return {};
    HipBlas api;
    auto rows=observed(api,hip_cards(api,"rocblas",api.fingerprint()));
    for(auto& d:rows) {d.trsm=api.blas.trsm_ready(); d.cgemm=api.blas.cgemm && api.blas.zgemm;}
    return rows;
}
void hip_gemm(const std::string& id,const Gemm& j) {
    if(!provider_allowed("rocblas")) throw std::runtime_error("HIP allocation is unavailable");
    HipBlas api;
    int idx=selected(hip_cards(api,"rocblas",api.fingerprint()),id,j.precision);
    multiply(api,idx,j,111,0); // rocblas_operation_none; rocblas_default_math disables XF32.
}
void cuda_cgemm(const std::string& id,const ComplexGemm& j) {
    if(!provider_allowed("cublas")) throw std::runtime_error("CUDA allocation is unavailable");
    CudaBlas api;
    const int idx=selected(cuda_cards(api,"cublas",api.fingerprint()),id,j.precision);
    complex_multiply(api,idx,j,0,api.major>=11?2:0);
}
void hip_cgemm(const std::string& id,const ComplexGemm& j) {
    if(!provider_allowed("rocblas")) throw std::runtime_error("HIP allocation is unavailable");
    HipBlas api;
    const int idx=selected(hip_cards(api,"rocblas",api.fingerprint()),id,j.precision);
    complex_multiply(api,idx,j,111,0);
}
void cuda_trsm(const std::string& id,const Trsm& job) {
    if(!provider_allowed("cublas")) throw std::runtime_error("CUDA allocation is unavailable");
    CudaBlas api;
    int idx=selected(cuda_cards(api,"cublas",api.fingerprint()),id,job.precision);
    int mode=api.major>=11?2:0;
    if(job.precision==Precision::single) triangular_solve(api,idx,job,api.blas.strsm,true,mode);
    else triangular_solve(api,idx,job,api.blas.dtrsm,true,mode);
}
void hip_trsm(const std::string& id,const Trsm& job) {
    if(!provider_allowed("rocblas")) throw std::runtime_error("HIP allocation is unavailable");
    HipBlas api;
    int idx=selected(hip_cards(api,"rocblas",api.fingerprint()),id,job.precision);
    if(job.precision==Precision::single) triangular_solve(api,idx,job,api.blas.strsm,false,0);
    else triangular_solve(api,idx,job,api.blas.dtrsm,false,0);
}
}
