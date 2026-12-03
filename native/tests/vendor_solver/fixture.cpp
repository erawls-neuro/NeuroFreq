// Synthetic LAPACK/BLAS entry points for exercising vendor ABI and error paths.
// The test implements tiny serial reference operations in host memory.
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <limits>
struct SolverState { bool query=false; };
static bool querying=false, workspaceBound=false;
static int queryCount=0;
extern "C" int nf_query_count(){return queryCount;}
template<class T> int potrf(bool lower,int n,T* a,int lda,int* info) {
    if(lda!=n || !info) return 5;
    auto element=[&](int i,int j)->T&{return lower?a[i+j*n]:a[j+i*n];};
    *info=0;
    for(int j=0;j<n;++j){
        for(int i=j;i<n;++i){
            T value=element(i,j);
            for(int k=0;k<j;++k)value-=element(i,k)*element(j,k);
            if(i==j){
                if(!(value>0)){*info=j+1;return 0;}
                value=std::sqrt(value);
            } else value/=element(j,j);
            element(i,j)=value;
        }
    }
    return 0;
}
template<class T> int cuda_potrf(int u,int n,T* a,int lda,T* work,int size,int* info) {
    if((u!=0 && u!=1) || !work || size!=1024 || std::getenv("NF_TEST_SOLVER_FAIL")) return 7;
    return potrf(u==0,n,a,lda,info);
}
template<class T> int roc_potrf(int u,int n,T* a,int lda,int* info) {
    if(u!=121 && u!=122) return 5;
    if(querying){++queryCount;return 9;}
    if(!workspaceBound || std::getenv("NF_TEST_SOLVER_FAIL")) return 7;
    return potrf(u==122,n,a,lda,info);
}
template<class T> int trsm(bool cuda,int side,int u,int trans,int diag,int n,int nrhs,const T* one,
                          const T* a,int lda,T* b,int ldb) {
    const bool lower=u==(cuda?0:122);
    if(side!=(cuda?0:141) || (u!=(cuda?1:121) && !lower) || trans!=(cuda?0:111) ||
       diag!=(cuda?0:131) || *one!=1 || lda!=n || ldb!=n) return 5;
    for(int col=0;col<nrhs;++col){
        T* rhs=b+col*n;
        for(int k=0;k<n;++k){
            int i=lower?k:n-1-k;
            for(int v=0;v<k;++v){int j=lower?v:n-1-v;rhs[i]-=a[i+n*j]*rhs[j];}
            rhs[i]/=a[i+n*i];
        }
    }
    return 0;
}
extern "C" {
int cusolverDnCreate(void** h){*h=new SolverState;return 0;}
int cusolverDnDestroy(void* h){delete static_cast<SolverState*>(h);return 0;}
int cusolverDnSetMathMode(void*,int mode){return mode==0?0:6;}
int rocblas_start_device_memory_size_query(void*){querying=true;workspaceBound=false;return 0;}
int rocblas_stop_device_memory_size_query(void*,std::size_t* n){querying=false;*n=4096;return 0;}
int rocblas_set_workspace(void*,void* p,std::size_t n){workspaceBound=p && (n==4096 || n==4194304);return workspaceBound?0:5;}
#define NF_SOLVER_IMPL(U,L,T) \
int cusolverDn##U##potrf_bufferSize(void*,int,int,T*,int,int* count){++queryCount;*count=1024;return 0;} \
int cusolverDn##U##potrf(void*,int u,int n,T* a,int ld,T* w,int z,int* i){return cuda_potrf(u,n,a,ld,w,z,i);} \
int rocsolver_##L##potrf(void*,int u,int n,T* a,int ld,int* i){return roc_potrf(u,n,a,ld,i);} \
int cublas##U##trsm_v2(void*,int s,int u,int t,int d,int n,int k,const T* o,const T* a,int m,T* b,int l){return trsm(true,s,u,t,d,n,k,o,a,m,b,l);} \
int rocblas_##L##trsm(void*,int s,int u,int t,int d,int n,int k,const T* o,const T* a,int m,T* b,int l){return trsm(false,s,u,t,d,n,k,o,a,m,b,l);}
NF_SOLVER_IMPL(S,s,float)
NF_SOLVER_IMPL(D,d,double)
}

// The driver and workspace ABI remain synthetic; LAPACK supplies a tested CPU
// counterpart for singular values on arbitrary rectangular calibration fixtures.
#include <algorithm>
#include <vector>
extern "C" {
void sgesvd_(const char*,const char*,const int*,const int*,float*,const int*,float*,float*,const int*,float*,const int*,float*,const int*,int*,std::size_t,std::size_t);
void dgesvd_(const char*,const char*,const int*,const int*,double*,const int*,double*,double*,const int*,double*,const int*,double*,const int*,int*,std::size_t,std::size_t);
}
template<class T, class F> int values(F lapack,int m,int n,T* a,T* s,int* info){
    if(std::getenv("NF_TEST_SVD_INFO")){*info=2;return 0;}
    if(std::getenv("NF_TEST_SVD_NAN")){*info=0;s[0]=std::numeric_limits<T>::quiet_NaN();return 0;}
    const int size=std::max(1024,5*n+m+32),one=1;
    std::vector<T> hostWork(size);T ignored=0;
    lapack("N","N",&m,&n,a,&m,s,&ignored,&one,&ignored,&one,hostWork.data(),&size,info,1,1);
    return 0;
}
extern "C" {
#define NF_SVD_IMPL(U,L,T) \
int cusolverDn##U##gesvd_bufferSize(void*,int m,int n,int* z){*z=std::max(1024,5*n+m+32);return 0;} \
int cusolverDn##U##gesvd(void*,signed char u,signed char vt,int m,int n,T* a,int lda,T* s,T* Umat,int ldu,T* Vmat,int ldv,T* w,int z,T* e,int* i){ \
    if(u!='N'||vt!='N'||n>m||lda!=m||Umat||Vmat||ldu!=1||ldv!=1||!w||z!=std::max(1024,5*n+m+32)||!e)return 5; \
    return values(L##gesvd_,m,n,a,s,i); } \
int rocsolver_##L##gesvd(void*,int u,int vt,int m,int n,T* a,int lda,T* s,T* Umat,int ldu,T* Vmat,int ldv,T* e,int algo,int* i){ \
    if(u!=194||vt!=194||n>m||lda!=m||Umat||Vmat||ldu!=1||ldv!=1||!e||algo!=201)return 5; \
    if(querying){++queryCount;return 9;} if(!workspaceBound)return 5; \
    return values(L##gesvd_,m,n,a,s,i); }
NF_SVD_IMPL(S,s,float)
NF_SVD_IMPL(D,d,double)
}
