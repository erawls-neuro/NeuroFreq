// Check triangle selection, CPU retries and ownership using byte-addressable test devices.
#include "nf_vendor.hpp"
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <cstdio>
#include <stdexcept>
#include <dlfcn.h>
using namespace nfvendor;
template<class Fn> void rejects(Fn fn){
    bool rejected=false;
    try{fn();}catch(const std::exception&){rejected=true;}
    assert(rejected);
}
template<class T> void exercise(bool cuda,Precision precision) {
    const auto solvers=cuda?cusolver_devices():rocsolver_devices();
    const auto blas=cuda?cuda_devices():hip_devices();
    assert(solvers.size()==2 && blas.size()==2 && blas[1].trsm && !solvers[1].library.empty());
    auto factor=cuda?cuda_chol:hip_chol;auto solve=cuda?cuda_trsm:hip_trsm;
    const auto id=solvers[1].id, blasId=blas[1].id;
    assert(solvers[1].svdvals && solvers[1].chol);
    auto values=cuda?cuda_svdvals:hip_svdvals;
    T tall[12]={3,0,0,0,0,4,0,0,0,0,0,0}, out[3]={};
    auto sv=Svdvals{precision,4,3,tall,out,1e7};
    values(id,sv);assert(out[0]==4 && out[1]==3 && out[2]==0 && tall[0]==3);
    setenv("NF_TEST_SVD_INFO","1",1);rejects([&](){values(id,sv);});unsetenv("NF_TEST_SVD_INFO");
    setenv("NF_TEST_SVD_NAN","1",1);rejects([&](){values(id,sv);});unsetenv("NF_TEST_SVD_NAN");
    sv.budgetBytes=256;rejects([&](){values(id,sv);});
    for(bool lower:{true,false}){
        // Numerical poison in the opposite triangle catches an orientation mistake.
        T a[4]={4,lower?T(2):T(-99),lower?T(-99):T(2),5},f[4]={};
        const unsigned active=lower?1:2, unused=lower?2:1;
        auto j=Chol{precision,2,lower,a,f,1e7};
        factor(id,j);
        assert(f[0]==2 && f[3]==2 && f[active]==1 && f[unused]==0);
        assert(a[unused]==-99);
        T rhs[6]={2,4,4,6,6,8},x[6]={};
        auto t=Trsm{precision,2,3,lower,f,rhs,x,1e7};
        solve(blasId,t);
        for(unsigned k=0;k<3;++k){
            assert(f[0]*x[2*k]+f[2]*x[2*k+1]==rhs[2*k]);
            assert(f[1]*x[2*k]+f[3]*x[2*k+1]==rhs[2*k+1]);
        }
        t.budgetBytes=256; rejects([&](){solve(blasId,t);});
        t.budgetBytes=1e7; f[0]=0; rejects([&](){solve(blasId,t);});
        // The operand matrix fits, but the queried work buffer does not.
        j.budgetBytes=256;rejects([&](){factor(id,j);});j.budgetBytes=1e7;
        a[active]=0;a[3]=-1;rejects([&](){factor(id,j);});
        a[3]=T(1e-30);rejects([&](){factor(id,j);});
        a[3]=4;
        setenv("NF_TEST_SOLVER_FAIL","1",1);rejects([&](){factor(id,j);});unsetenv("NF_TEST_SOLVER_FAIL");
        setenv("NF_TEST_READ_FAIL","1",1);rejects([&](){factor(id,j);});unsetenv("NF_TEST_READ_FAIL");
        setenv("NF_TEST_ALLOC_FAIL","1",1);rejects([&](){factor(id,j);});unsetenv("NF_TEST_ALLOC_FAIL");
    }
}
int main() {
    for(bool cuda:{true,false}) {
        exercise<float>(cuda,Precision::single);exercise<double>(cuda,Precision::dbl);
    }
    void* drv=dlopen("libcuda.so.1",RTLD_LOCAL|RTLD_NOW);assert(drv);
    auto count=reinterpret_cast<int(*)(int)>(dlsym(drv,"nf_mock_counters"));assert(count);
    for(int i=0;i<=3;++i) assert(count(i)==0); // current device, contexts, handles, buffers
    auto created=count(5);
    setenv("SLURM_JOB_ID","synthetic",1);
    assert(cusolver_devices().empty() && rocsolver_devices().empty());
    setenv("CUDA_VISIBLE_DEVICES","GPU-01010101-0101-0101-0101-010101010101,GPU-02020202-0202-0202-0202-020202020202",1);
    assert(cusolver_devices().size()==2 && rocsolver_devices().empty());
    unsetenv("CUDA_VISIBLE_DEVICES");
    setenv("ROCR_VISIBLE_DEVICES","GPU-1111111111111111,GPU-2222222222222222",1);
    assert(rocsolver_devices().size()==2 && cusolver_devices().empty());
    assert(count(5)>created); dlclose(drv);
    std::puts("PASS CUDA/ROCm simulated POTRF/TRSM/GESVD ABI, layout, INFO, budgets, cleanup and allocation identity.");
}
