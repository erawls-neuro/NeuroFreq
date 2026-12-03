// A deterministic host-only fixture for the public CUDA/HIP and BLAS C ABI.
// Deliberately require column-major leading dimensions and full-precision modes.
#include <cstdint>
#include <complex>
#include <cstdlib>
#include <cstring>
#include <cstdio>
#include <vector>
namespace {
int current=0,contexts=0,handles=0,buffers=0,allocations=0,creations=0,handlesMade=0;
std::vector<int> stack;
bool flag(const char* x){return std::getenv(x)!=nullptr;}
struct Blas { int mode=-1; int atomics=-1; };
template<class T> int gemm(void* h,int na,int nb,int m,int n,int k,const T* alpha,
        const T* a,int lda,const T* b,int ldb,const T* beta,T* c,int ldc,bool cuda){
    const Blas& ctx=*static_cast<Blas*>(h);
    if(na!=(cuda?0:111) || nb!=na || lda!=m || ldb!=k || ldc!=m ||
       *alpha!=T(1) || *beta!=T(0) || ctx.mode!=(cuda?2:0) || ctx.atomics!=0 || flag("NF_TEST_GEMM_FAIL"))return 7;
    for(int j=0;j<n;++j)for(int i=0;i<m;++i){
        T acc=0; for(int q=0;q<k;++q)acc+=a[q*m+i]*b[j*k+q];
        c[j*m+i]=acc;
    }
    return 0;
}
int alloc(void** p,std::size_t n){
    if(flag("NF_TEST_ALLOC_FAIL") && buffers==1)return 2;
    *p=std::malloc(n); if(!*p)return 2; ++buffers; ++allocations;return 0;
}
int free_buf(void* p){--buffers; std::free(p);return 0;}
int create(void** h){*h=new Blas; ++handles; ++handlesMade; return 0;}
int destroy(void* h){delete static_cast<Blas*>(h);--handles;return 0;}
int mode(void* h,int v){static_cast<Blas*>(h)->mode=v;return 0;}
int atomics(void* h,int v){static_cast<Blas*>(h)->atomics=v;return 0;}
}
extern "C" {
int nf_mock_counters(int i){int v[]={current,contexts,handles,buffers,allocations,creations,handlesMade};return v[i];}
int cuInit(unsigned){return 0;}
int cuDeviceGetCount(int* n){*n=flag("NF_TEST_ONE")?1:2;return 0;}
int cuDriverGetVersion(int* n){*n=12060;return 0;}
int cuDeviceGet(int* d,int i){*d=i;return 0;}
int cuDeviceGetAttribute(int* x,int tag,int){*x=tag==75?8:tag==76?6:tag==16?24:0;return 0;}
int cuDeviceGetName(char* p,int n,int i){std::snprintf(p,n,"Fixture %d",i);return 0;}
int cuDeviceGetPCIBusId(char* p,int n,int i){std::snprintf(p,n,"0000:0%d:00.0",i+1);return 0;}
int cuDeviceGetUuid_v2(void* p,int i){std::memset(p,flag("NF_TEST_ZERO")?0:(flag("NF_TEST_DUP")?1:i+1),16);return 0;}
int cuDeviceGetUuid(void* p,int i){cuDeviceGetUuid_v2(p,i);if(flag("NF_TEST_MIG")) static_cast<char*>(p)[1]=0;return 0;}
int cuDevicePrimaryCtxRetain(void** c,int i){*c=reinterpret_cast<void*>(std::uintptr_t(i+1));++contexts;++creations;return 0;}
int cuDevicePrimaryCtxRelease_v2(int){--contexts;return 0;}
int cuCtxPushCurrent_v2(void* c){stack.push_back(current);current=int(reinterpret_cast<std::uintptr_t>(c))-1;return 0;}
int cuCtxPopCurrent_v2(void** c){*c=reinterpret_cast<void*>(std::uintptr_t(current+1));current=stack.back();stack.pop_back();return 0;}
int cuMemGetInfo_v2(std::size_t* f,std::size_t* t){*f=268435456;*t=*f*2;return 0;}
int cuMemAlloc_v2(std::uint64_t* p,std::size_t n){void* v=nullptr;int rc=alloc(&v,n);*p=reinterpret_cast<std::uintptr_t>(v);return rc;}
int cuMemFree_v2(std::uint64_t p){return free_buf(reinterpret_cast<void*>(p));}
int cuMemcpyHtoD_v2(std::uint64_t d,const void* h,std::size_t n){std::memcpy(reinterpret_cast<void*>(d),h,n);return 0;}
int cuMemcpyDtoH_v2(void* h,std::uint64_t d,std::size_t n){if(flag("NF_TEST_READ_FAIL"))return 7;std::memcpy(h,reinterpret_cast<void*>(d),n);return 0;}
int cublasGetProperty(int n,int* v){*v=n==0?12:2;return 0;}
int cublasCreate_v2(void** h){return create(h);}
int cublasDestroy_v2(void* h){return destroy(h);}
int cublasSetWorkspace_v2(void*,void* p,std::size_t n){return p && n==4*1024*1024 ? 0:7;}
int cublasSetMathMode(void* h,int m){return mode(h,m);}
int cublasSetAtomicsMode(void* h,int m){return atomics(h,m);}
int hipGetDeviceCount(int* n){return cuDeviceGetCount(n);}
int hipRuntimeGetVersion(int* n){*n=60400000;return 0;}
int hipDriverGetVersion(int* n){*n=60400000;return 0;}
int hipDeviceGetAttribute(int* v,int t,int){*v=t==16?0:64;return 0;}
int hipDeviceGetName(char* p,int n,int i){return cuDeviceGetName(p,n,i);}
int hipDeviceGetPCIBusId(char* p,int n,int i){std::snprintf(p,n,"0000:0%d:00.0",i+3);return 0;}
int hipDeviceGetUuid(void* p,int i){std::memset(p,flag("NF_TEST_ZERO")?'0':(flag("NF_TEST_DUP")?'1':'1'+i),16);return 0;}
int hipGetDevice(int* d){*d=current;return 0;}
int hipSetDevice(int d){current=d; ++creations;return 0;}
int hipMemGetInfo(std::size_t* f,std::size_t* t){return cuMemGetInfo_v2(f,t);}
int hipMalloc(void** p,std::size_t n){return alloc(p,n);}
int hipFree(void* p){return free_buf(p);}
int hipMemcpy(void* d,const void* s,std::size_t n,int dir){if(dir==2 && flag("NF_TEST_READ_FAIL"))return 7;std::memcpy(d,s,n);return 0;}
int rocblas_get_version_string(char* p,std::size_t n){std::snprintf(p,n,"4.5-fixture");return 0;}
int rocblas_create_handle(void** h){return create(h);}
int rocblas_destroy_handle(void* h){return destroy(h);}
int rocblas_set_workspace(void* h,void* p,std::size_t n){return cublasSetWorkspace_v2(h,p,n);}
int rocblas_set_math_mode(void* h,int m){return mode(h,m);}
int rocblas_set_atomics_mode(void* h,int m){return atomics(h,m);}
#define NF_MOCK_GEMM(name,T,cuda) int name(void* h,int ta,int tb,int m,int n,int k,const T* a, \
    const T* A,int lda,const T* B,int ldb,const T* b,T* C,int ldc){return gemm(h,ta,tb,m,n,k,a,A,lda,B,ldb,b,C,ldc,cuda);}
NF_MOCK_GEMM(cublasCgemm_v2,std::complex<float>,true)
NF_MOCK_GEMM(cublasZgemm_v2,std::complex<double>,true)
NF_MOCK_GEMM(rocblas_cgemm,std::complex<float>,false)
NF_MOCK_GEMM(rocblas_zgemm,std::complex<double>,false)
NF_MOCK_GEMM(cublasSgemm_v2,float,true)
NF_MOCK_GEMM(cublasDgemm_v2,double,true)
NF_MOCK_GEMM(rocblas_sgemm,float,false)
NF_MOCK_GEMM(rocblas_dgemm,double,false)
}
