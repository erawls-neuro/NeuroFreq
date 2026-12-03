// Forward and inverse transforms on two independently identifiable endpoints.
// All device allocations and vendor plans must unwind on every error.
#include "../../vendor/nf_vendor.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <dlfcn.h>
#include <iostream>
#include <stdexcept>
using namespace nfvendor;
using Run=void (*)(const std::string&,const Fft&);
template<class T> void cases(const std::string& id,Run fft,Precision precision){
    const int n=5,batch=2;
    T input[n*batch]={1,0,0,0,0,0,0,2,0,0},imag[n*batch]={};
    T output[n*batch],qi[n*batch], restored[n*batch],ri[n*batch];
    for(bool isComplex:{false,true}) {
        imag[0]=T(-1.25);imag[5]=T(.5);
        Fft forward{precision,n,batch,false,input,isComplex?imag:nullptr,output,qi,4096};
        fft(id,forward);
        for(int k=0;k<n;k++){
            assert(std::abs(output[k]-1)<1e-6);
            assert(std::abs(qi[k]-(isComplex?imag[0]:0))<1e-6);
            const double ph=-4*std::acos(-1.0)*k/n;
            assert(std::abs(output[n+k]-2*std::cos(ph))<1e-5);
            assert(std::abs(qi[n+k]-(2*std::sin(ph)+(isComplex?imag[5]:0)))<1e-5);
        }
        Fft inverse{precision,n,batch,true,output,qi,restored,ri,4096};
        fft(id,inverse);
        for(int k=0;k<n*batch;k++) {
            assert(std::abs(restored[k]-input[k])<1e-5);
            assert(std::abs(ri[k]-(isComplex?imag[k]:0))<1e-5);
        }
        forward.budgetBytes=sizeof(T)*2*n*batch;
        bool denied=false;try {fft(id,forward);} catch(const std::exception&){denied=true;}
        assert(denied);
        forward.budgetBytes=4096;
        for(const char* fault:{"NF_TEST_PLAN_FAIL","NF_TEST_ALLOC_FAIL","NF_TEST_FFT_FAIL","NF_TEST_READ_FAIL"}){
            setenv(fault,"1",1);denied=false;
            try{fft(id,forward);}catch(const std::exception&){denied=true;}
            unsetenv(fault);assert(denied);
        }
    }
}
int main(){
    auto cuda=cufft_devices(),amd=rocfft_devices(); assert(cuda.size()==2 && amd.size()==2);
    assert(cuda[1].backend=="cufft" && amd[1].backend=="rocfft" && amd[1].library.find("hipFFT")!=std::string::npos);
    for(bool nvidia:{false,true}){
        auto run=nvidia?cuda_fft:hip_fft; auto target=nvidia?cuda[1]:amd[1];
        cases<float>(target.id,run,Precision::single);
        cases<double>(target.id,run,Precision::dbl);
    }
    assert(!std::getenv("NF_TEST_TOUCHED_BLAS"));
    void* d=dlopen("libnf_driver_fixture.so",RTLD_NOW);assert(d);
    auto counts=reinterpret_cast<int(*)(int)>(dlsym(d,"nf_mock_counters"));
    assert(counts && counts(0)==0 && counts(1)==0 && counts(3)==0);
    void* lib=dlopen("libnf_fft_fixture.so",RTLD_NOW);assert(lib);
    auto live=reinterpret_cast<int(*)()>(dlsym(lib,"nf_fft_live"));assert(live && !live());
    setenv("CUDA_VISIBLE_DEVICES","0",1);assert(cufft_devices().empty() && rocfft_devices().empty());
    unsetenv("CUDA_VISIBLE_DEVICES");
    setenv("NF_TEST_ONE","1",1);
    setenv("CUDA_VISIBLE_DEVICES","GPU-01010101-0101-0101-0101-010101010101",1);
    assert(cufft_devices().size()==1 && rocfft_devices().empty());unsetenv("CUDA_VISIBLE_DEVICES");
    setenv("ROCR_VISIBLE_DEVICES",amd[0].rocrUuid.c_str(),1);
    assert(rocfft_devices().size()==1 && cufft_devices().empty());
    std::cout<<"PASS independent cuFFT and AMD hipFFT/rocFFT ABI, normalized batched complex transforms, workspace, failures and UUID allocations.\n";
}
