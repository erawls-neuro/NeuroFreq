// Real single/double Cholesky and values-only SVD through vendor LAPACK-style APIs.
// POTRF consumes only the requested triangle. Positive INFO or a marginal
// pivot returns control to the host so its partial factor/error contract wins.
#include "nf_gpu_runtime.hpp"
#include "nf_solver_checks.hpp"
#include <memory>

namespace nfvendor {
namespace {
using namespace gpu;
using Create = Status (NF_GPU_CALL *)(Handle*);
using Destroy = Status (NF_GPU_CALL *)(Handle);
using Mode = Status (NF_GPU_CALL *)(Handle,int);
template<class T> using CudaSize = Status (NF_GPU_CALL *)(Handle,int,int,T*,int,int*);
template<class T> using CudaPotrf = Status (NF_GPU_CALL *)(Handle,int,int,T*,int,T*,int,int*);
template<class T> using RocPotrf = Status (NF_GPU_CALL *)(Handle,int,int,T*,int,int*);

using SvdSize = Status (NF_GPU_CALL *)(Handle,int,int,int*);
template<class T> using CudaGesvd = Status (NF_GPU_CALL *)(Handle,signed char,signed char,int,int,T*,int,T*,T*,int,T*,int,T*,int,T*,int*);
template<class T> using RocGesvd = Status (NF_GPU_CALL *)(Handle,int,int,int,int,T*,int,T*,T*,int,T*,int,T*,int,int*);

struct CudaSolver : Cuda {
    CudaSolver():Cuda({
#ifdef _WIN32
        "cusolver64_12.dll","cusolver64_11.dll","cusolver64_10.dll"
#else
        "libcusolver.so.12","libcusolver.so.11","libcusolver.so.10","libcusolver.so"
#endif
    }) {}
    Create create=lib.get<Create>("cusolverDnCreate");
    Destroy destroy=lib.get<Destroy>("cusolverDnDestroy");
    Mode mode=lib.get<Mode>("cusolverDnSetMathMode");
    CudaSize<float> sSize=lib.get<CudaSize<float>>("cusolverDnSpotrf_bufferSize");
    CudaSize<double> dSize=lib.get<CudaSize<double>>("cusolverDnDpotrf_bufferSize");
    CudaPotrf<float> sPotrf=lib.get<CudaPotrf<float>>("cusolverDnSpotrf");
    CudaPotrf<double> dPotrf=lib.get<CudaPotrf<double>>("cusolverDnDpotrf");
    SvdSize svdSizeS=lib.get<SvdSize>("cusolverDnSgesvd_bufferSize"),svdSizeD=lib.get<SvdSize>("cusolverDnDgesvd_bufferSize");
    CudaGesvd<float> sSvd=lib.get<CudaGesvd<float>>("cusolverDnSgesvd");
    CudaGesvd<double> dSvd=lib.get<CudaGesvd<double>>("cusolverDnDgesvd");
    bool chol_ready() const {return sSize && dSize && sPotrf && dPotrf;}
    bool svd_ready() const {return svdSizeS && svdSizeD && sSvd && dSvd;}
    std::string fingerprint() const {
        if(!ready() || !create || !destroy || (!chol_ready() && !svd_ready())) return {};
        const auto identity=lib.identity("cusolverDnCreate");
        return identity.empty()?std::string():"cuSOLVER|"+identity;
    }
};

struct RocSolver : Hip {
    RocSolver():Hip({
#ifdef _WIN32
        "rocsolver.dll"
#else
        "librocsolver.so.0","librocsolver.so"
#endif
    }) {}
    // A rocSOLVER handle belongs to the exact rocBLAS instance that the
    // solver uses internally. On ELF, symbol lookup includes dependencies.
#ifdef _WIN32
    Library blas{imported_runtime(lib.module(),"rocblas_create_handle",{"rocblas.dll"})};
#else
    const Library& blas=lib;
#endif
    Create create=blas.get<Create>("rocblas_create_handle");
    Destroy destroy=blas.get<Destroy>("rocblas_destroy_handle");
    Mode mode=blas.get<Mode>("rocblas_set_math_mode");
    Mode atomics=blas.get<Mode>("rocblas_set_atomics_mode");
    Status (NF_GPU_CALL *start)(Handle)=blas.get<decltype(start)>("rocblas_start_device_memory_size_query");
    Status (NF_GPU_CALL *stop)(Handle,std::size_t*)=blas.get<decltype(stop)>("rocblas_stop_device_memory_size_query");
    Status (NF_GPU_CALL *bind)(Handle,void*,std::size_t)=blas.get<decltype(bind)>("rocblas_set_workspace");
    RocPotrf<float> sPotrf=lib.get<RocPotrf<float>>("rocsolver_spotrf");
    RocPotrf<double> dPotrf=lib.get<RocPotrf<double>>("rocsolver_dpotrf");
    RocGesvd<float> sSvd=lib.get<RocGesvd<float>>("rocsolver_sgesvd");
    RocGesvd<double> dSvd=lib.get<RocGesvd<double>>("rocsolver_dgesvd");
    bool chol_ready() const {return sPotrf && dPotrf;}
    bool svd_ready() const {return sSvd && dSvd;}
    std::string fingerprint() const {
        if(!ready() || !create || !destroy || !mode || !atomics || !start || !stop || !bind || (!chol_ready() && !svd_ready())) return {};
#ifndef _WIN32
        auto global=reinterpret_cast<Create>(dlsym(RTLD_DEFAULT,"rocblas_create_handle"));
        if(global && global!=create) return {};
#endif
        const auto solverId=lib.identity(chol_ready()?"rocsolver_spotrf":"rocsolver_sgesvd"), blasId=blas.identity("rocblas_create_handle");
        return solverId.empty() || blasId.empty()?std::string():"rocSOLVER|"+solverId+"|rocBLAS|"+blasId;
    }
};

struct SolverHandle {
    Handle value=nullptr;
    Destroy destroy;
    SolverHandle(Create create,Destroy release):destroy(release){ check(create(&value),"create solver handle"); }
    ~SolverHandle(){ if(value) destroy(value); }
    SolverHandle(const SolverHandle&)=delete;
    SolverHandle& operator=(const SolverHandle&)=delete;
};

// The CUDA query returns elements of the factor's precision. rocBLAS query
// mode returns bytes and distinguishes a growing/unchanged workspace estimate.
template<class T> std::size_t cuda_space(CudaSize<T> fn,Handle h,int u,int n,T* a) {
    int count=0; check(fn(h,u,n,a,n,&count),"cuSOLVER POTRF workspace query");
    if(count<0 || static_cast<std::size_t>(count)>std::numeric_limits<std::size_t>::max()/sizeof(T))
        throw std::runtime_error("Invalid cuSOLVER workspace count");
    return static_cast<std::size_t>(count)*sizeof(T);
}
std::size_t workspace(CudaSolver& s,Handle h,int u,int n,float* a,int*) {return cuda_space(s.sSize,h,u,n,a);}
std::size_t workspace(CudaSolver& s,Handle h,int u,int n,double* a,int*) {return cuda_space(s.dSize,h,u,n,a);}
template<class Fn> std::size_t roc_space(RocSolver& s,Handle h,Fn call) {
    check(s.start(h),"begin rocSOLVER workspace query");
    int status=call();
    std::size_t bytes=0; check(s.stop(h,&bytes),"end rocSOLVER workspace query");
    if(status!=0 && status!=9 && status!=10) check(status,"rocSOLVER workspace query");
    return bytes;
}
std::size_t workspace(RocSolver& s,Handle h,int u,int n,float* a,int* i){return roc_space(s,h,[&](){return s.sPotrf(h,u,n,a,n,i);});}
std::size_t workspace(RocSolver& s,Handle h,int u,int n,double* a,int* i){return roc_space(s,h,[&](){return s.dPotrf(h,u,n,a,n,i);});}

void prepare(CudaSolver& s,Handle h) {if(s.mode) check(s.mode(h,0),"select cuSOLVER default arithmetic");}
void prepare(RocSolver& s,Handle h) {
    check(s.mode(h,0),"select rocBLAS default arithmetic");
    check(s.atomics(h,0),"disable atomic accumulation");
}
template<class T> void factor(RocSolver& s,RocPotrf<T> fn,Handle h,int u,int n,T* a,void* work,std::size_t bytes,int* info) {
    check(s.bind(h,work,bytes),"set bounded rocSOLVER workspace");
    check(fn(h,u,n,a,n,info),"rocSOLVER POTRF");
}
void potrf(RocSolver& s,Handle h,int u,int n,float* a,void* w,std::size_t z,int* i){factor(s,s.sPotrf,h,u,n,a,w,z,i);}
void potrf(RocSolver& s,Handle h,int u,int n,double* a,void* w,std::size_t z,int* i){factor(s,s.dPotrf,h,u,n,a,w,z,i);}
void potrf(CudaSolver& s,Handle h,int u,int n,float* a,void* w,std::size_t z,int* i) {
    check(s.sPotrf(h,u,n,a,n,static_cast<float*>(w),static_cast<int>(z/sizeof(float)),i),"cuSOLVER SPOTRF");
}
void potrf(CudaSolver& s,Handle h,int u,int n,double* a,void* w,std::size_t z,int* i) {
    check(s.dPotrf(h,u,n,a,n,static_cast<double*>(w),static_cast<int>(z/sizeof(double)),i),"cuSOLVER DPOTRF");
}

template<class Api> std::size_t live_free(Api& api) {
    std::size_t free=0,total=0; check(api.memory(&free,&total),"measure solver headroom");
    if(!total || free>total) throw std::runtime_error("Unknown solver headroom");
    return free;
}
// A solver handle can allocate internal state. Charge any observed growth
// as well as requested operands and workspace against fresh headroom and the
// caller's budget. Declare scratch before handle so the handle is destroyed
// first even if an upload, query, factorization or download fails.
template<class Api> class SolverSession {
    Api& api;
    typename Api::Scope context;
    long double inputs;
    double budget;
    std::size_t before,handleCost;
    std::unique_ptr<Buffer<Api>> scratch;
    static std::size_t checked_free(Api& api,long double inputs,double budget) {
        auto available=live_free(api);
        if(!(inputs<=budget) || inputs>available) throw std::runtime_error("Solver operands exceed budget");
        return available;
    }
public:
    SolverHandle handle;
    SolverSession(Api& api,int ordinal,long double inputs,double budget)
        :api(api),context(api,ordinal),inputs(inputs),budget(budget),before(checked_free(api,inputs,budget)),
         handleCost(0),handle(api.create,api.destroy) {
        prepare(api,handle.value);
        auto after=live_free(api); handleCost=std::max(before,after)-after;
        if(inputs>after || inputs+handleCost>budget) throw std::runtime_error("Solver handle and operands exceed budget");
    }
    void* reserve(std::size_t bytes) {
        auto live=live_free(api);
        long double charged=std::max(inputs+handleCost,static_cast<long double>(std::max(before,live)-live));
        if(bytes>live || charged+bytes>budget) throw std::runtime_error("Solver workspace exceeds budget");
        scratch.reset(new Buffer<Api>(api,bytes));
        return scratch->pointer();
    }
    void check_info(typename Api::Address deviceInfo) {
        int info=-1; check(api.download(&info,deviceInfo,sizeof(info)),"read solver INFO");
        if(info) throw std::runtime_error("Factorization requires CPU reference (INFO="+std::to_string(info)+")");
    }
};

template<class T,class Api> void cholesky(Api& api,int ordinal,const Chol& j,int uplo) {
    const auto bytes=matrix_bytes(j.n,j.n,sizeof(T)); const int n=static_cast<int>(j.n);
    if(!j.a || !j.c || !api.chol_ready()) throw std::runtime_error("Invalid or unavailable POTRF");
    SolverSession<Api> session(api,ordinal,static_cast<long double>(bytes)+sizeof(int),j.budgetBytes);
    Handle h=session.handle.value;
    Buffer<Api> a(api,bytes),status(api,sizeof(int));
    T* factorData=static_cast<T*>(a.pointer()); int* deviceInfo=static_cast<int*>(status.pointer());
    check(api.upload(a.value,j.a,bytes),"upload POTRF input");
    auto asked=workspace(api,h,uplo,n,factorData,deviceInfo);
    // A tiny user-owned allocation also serves APIs returning a zero work
    // count, without re-enabling rocBLAS's managed, growable memory pool.
    const std::size_t workBytes=std::max(asked,sizeof(T));
    void* work=session.reserve(workBytes);
    potrf(api,h,uplo,n,factorData,work,workBytes,deviceInfo);
    session.check_info(status.value);
    check(api.download(j.c,a.value,bytes),"download Cholesky factor");
    finish_chol<T>(j);
}

// Both GESVD variants destroy A. S contains min(m,n) values, E carries
// bidiagonal scratch/nonconvergence diagnostics. Neither U nor V is computed.
template<class T> struct SvdBuffers {T* a; T* s; T* e; int* info;};
template<class T> void cuda_values(CudaGesvd<T> call,SvdSize query,SolverSession<CudaSolver>& session,int m,int n,SvdBuffers<T> b) {
    const auto h=session.handle.value; int count=0;
    check(query(h,m,n,&count),"cuSOLVER GESVD workspace query");
    if(count<0 || static_cast<std::size_t>(count)>std::numeric_limits<std::size_t>::max()/sizeof(T))
        throw std::runtime_error("Invalid GESVD workspace size");
    const std::size_t bytes=static_cast<std::size_t>(std::max(count,1))*sizeof(T);
    T* work=static_cast<T*>(session.reserve(bytes));
    check(call(h,'N','N',m,n,b.a,m,b.s,nullptr,1,nullptr,1,work,count,b.e,b.info),"cuSOLVER GESVD values");
}
template<class T> void roc_values(RocSolver& api,RocGesvd<T> fn,SolverSession<RocSolver>& session,int m,int n,SvdBuffers<T> b) {
    const auto h=session.handle.value;
    // rocblas_svect_none=194, rocblas_outofplace=201. U and V are never referenced.
    auto call=[&](){return fn(h,194,194,m,n,b.a,m,b.s,nullptr,1,nullptr,1,b.e,201,b.info);};
    const std::size_t bytes=std::max(roc_space(api,h,call),sizeof(T));
    check(api.bind(h,session.reserve(bytes),bytes),"set bounded GESVD workspace");
    check(call(),"rocSOLVER GESVD values");
}
void gesvd(CudaSolver& a,SolverSession<CudaSolver>& s,int m,int n,SvdBuffers<float> b){cuda_values(a.sSvd,a.svdSizeS,s,m,n,b);}
void gesvd(CudaSolver& a,SolverSession<CudaSolver>& s,int m,int n,SvdBuffers<double> b){cuda_values(a.dSvd,a.svdSizeD,s,m,n,b);}
void gesvd(RocSolver& a,SolverSession<RocSolver>& s,int m,int n,SvdBuffers<float> b){roc_values(a,a.sSvd,s,m,n,b);}
void gesvd(RocSolver& a,SolverSession<RocSolver>& s,int m,int n,SvdBuffers<double> b){roc_values(a,a.dSvd,s,m,n,b);}

template<class T,class Api> void singular_values(Api& api,int ordinal,const Svdvals& j) {
    if(!j.a || !j.s || j.m<j.n || !api.svd_ready()) throw std::runtime_error("GESVD needs a supported tall real matrix");
    const std::size_t matrix=matrix_bytes(j.m,j.n,sizeof(T));
    const std::size_t values=j.n*sizeof(T), offdiag=std::max(j.n-1,std::size_t(1))*sizeof(T);
    SolverSession<Api> session(api,ordinal,static_cast<long double>(matrix)+values+offdiag+sizeof(int),j.budgetBytes);
    Buffer<Api> a(api,matrix),s(api,values),e(api,offdiag),info(api,sizeof(int));
    check(api.upload(a.value,j.a,matrix),"upload GESVD input");
    SvdBuffers<T> b={static_cast<T*>(a.pointer()),static_cast<T*>(s.pointer()),static_cast<T*>(e.pointer()),
                     static_cast<int*>(info.pointer())};
    gesvd(api,session,static_cast<int>(j.m),static_cast<int>(j.n),b);
    session.check_info(info.value);
    check(api.download(j.s,s.value,values),"download singular values");
    T previous=std::numeric_limits<T>::infinity();
    const T* output=static_cast<const T*>(j.s);
    for(std::size_t i=0;i<j.n;++i) {
        if(!std::isfinite(output[i]) || !(output[i]>=0 && output[i]<=previous))
            throw std::runtime_error("Invalid values returned by GESVD");
        previous=output[i];
    }
}

template<class Api> void run(Api& api,int ordinal,const Chol& j,int uplo) {
    if(j.precision==Precision::single) cholesky<float>(api,ordinal,j,uplo);
    else cholesky<double>(api,ordinal,j,uplo);
}
}

std::vector<Device> cusolver_devices() {
    if(!provider_allowed("cusolver")) return {};
    CudaSolver api;
    auto rows=observed(api,cuda_cards(api,"cusolver",api.fingerprint()));
    for(auto& row:rows) {row.chol=api.chol_ready();row.svdvals=api.svd_ready();}
    return rows;
}
void cuda_chol(const std::string& id,const Chol& j) {
    if(!provider_allowed("cusolver")) throw std::runtime_error("cuSOLVER excluded by allocation");
    CudaSolver api;
    int ord=selected(cuda_cards(api,"cusolver",api.fingerprint()),id,j.precision);
    run(api,ord,j,j.lower?0:1);
}
std::vector<Device> rocsolver_devices() {
    if(!provider_allowed("rocsolver")) return {};
    RocSolver api;
    auto rows=observed(api,hip_cards(api,"rocsolver",api.fingerprint()));
    for(auto& row:rows) {row.chol=api.chol_ready();row.svdvals=api.svd_ready();}
    return rows;
}
void hip_chol(const std::string& id,const Chol& j) {
    if(!provider_allowed("rocsolver")) throw std::runtime_error("rocSOLVER excluded by allocation");
    RocSolver api;
    int ord=selected(hip_cards(api,"rocsolver",api.fingerprint()),id,j.precision);
    run(api,ord,j,j.lower?122:121);
}
void cuda_svdvals(const std::string& id,const Svdvals& j) {
    if(!provider_allowed("cusolver")) throw std::runtime_error("cuSOLVER excluded by allocation");
    CudaSolver api;
    int ord=selected(cuda_cards(api,"cusolver",api.fingerprint()),id,j.precision);
    if(j.precision==Precision::single) singular_values<float>(api,ord,j);
    else singular_values<double>(api,ord,j);
}
void hip_svdvals(const std::string& id,const Svdvals& j) {
    if(!provider_allowed("rocsolver")) throw std::runtime_error("rocSOLVER excluded by allocation");
    RocSolver api;
    int ord=selected(hip_cards(api,"rocsolver",api.fingerprint()),id,j.precision);
    if(j.precision==Precision::single) singular_values<float>(api,ord,j);
    else singular_values<double>(api,ord,j);
}
}
