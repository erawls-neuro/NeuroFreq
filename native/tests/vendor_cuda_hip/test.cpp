// Adapter-level host fixture: validate strides, math modes and all cleanup
// paths without a CUDA installation or a ROCm device.
#include "nf_vendor.hpp"
#include "nf_visibility.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <dlfcn.h>
#include <iostream>
#include <stdexcept>
using namespace nfvendor;
namespace {
using Probe=std::vector<Device>(*)();
using Run=void(*)(const std::string&,const Gemm&);
void check_rusticl_visibility() {
    // Bare driver names enable discovery without hiding individual GPUs.
    for(const char* value:{"iris","iris,radeonsi","future_driver2"}) {
        setenv("RUSTICL_ENABLE",value,1); assert(!allocation_restricted());
    }
    setenv("SLURM_JOB_ID","12",1); assert(!provider_allowed("clblast"));
    setenv("CUDA_VISIBLE_DEVICES","GPU-01010101-0101-0101-0101-010101010101",1);
    assert(provider_allowed("cublas") && !provider_allowed("clblast"));
    unsetenv("SLURM_JOB_ID"); unsetenv("CUDA_VISIBLE_DEVICES");
    for(const char* value:{"","iris:1","iris,radeonsi:1","iris,","iris,,foo","0","iris\n"}) {
        setenv("RUSTICL_ENABLE",value,1);
        assert(allocation_restricted() && !provider_allowed("clblast"));
    }
    setenv("RUSTICL_ENABLE","iris",1);
    for(const char* value:{"","gpu"}) {
        setenv("RUSTICL_DEVICE_TYPE",value,1);
        assert(allocation_restricted() && !provider_allowed("clblast"));
    }
    unsetenv("RUSTICL_ENABLE");unsetenv("RUSTICL_DEVICE_TYPE");
}
template<class F> bool refused(F f) {
    try { f(); } catch (const std::runtime_error&) { return true; } return false;
}
template<class T> void compare(Run run,const std::string& id,Precision p) {
    T a[]={1,2,-1,3,2,4}, b[]={3,-1,2,1,0,1,2,4,-1,0,2,-3}; // (2x3)*(3x4)
    T c[8]={}; Gemm job{p,2,4,3,a,b,c}; run(id,job);
    for(int j=0;j<4;++j) for(int i=0;i<2;++i){
        T total=0;for(int k=0;k<3;++k)total+=a[i+k*2]*b[k+j*3];
        assert(c[i+j*2]==total);
    }
}
void check_provider(bool cuda,int (*state)(int)){
    Probe probe=cuda?cuda_devices:hip_devices; Run run=cuda?cuda_gemm:hip_gemm;
    auto ds=probe(); assert(ds.size()==2 && ds[0].id!=ds[1].id && state(0)==0);
    const std::string id=ds[1].id; assert(ds[1].fp64 && ds[1].freeBytes==268435456);
    assert(ds[1].library.find(cuda?"cuBLAS 12.2.2|":"rocBLAS 4.5-fixture|")==0);
    compare<float>(run,id,Precision::single); compare<double>(run,id,Precision::dbl);
    float a=1,b=2,c=0;
    Gemm tight{Precision::single,1,1,1,&a,&b,&c,12};
    int allocations=state(4);
    assert(refused([&](){run(id,tight);}) && state(4)==allocations);
    for(const char* key:{"NF_TEST_ALLOC_FAIL","NF_TEST_GEMM_FAIL","NF_TEST_READ_FAIL"}){
        setenv(key,"1",1);
        assert(refused([&](){compare<float>(run,id,Precision::single);}));
        unsetenv(key);
        assert(state(0)==0 && state(1)==0 && state(2)==0 && state(3)==0);
    }
    assert(refused([&](){compare<double>(run,"not-this-device",Precision::dbl);}));
    for(const char* key:{"NF_TEST_DUP","NF_TEST_ZERO"}){
        setenv(key,"1",1); int prior=state(5);
        assert(probe().empty() && refused([&](){compare<float>(run,id,Precision::single);}));
        assert(state(5)==prior); unsetenv(key);
    }
    if(cuda){
        setenv("NF_TEST_MIG","1",1); int prior=state(5);
        assert(probe().empty()); assert(state(5)==prior); unsetenv("NF_TEST_MIG");
    }
    // A long-lived runtime may retain a superset after an allocation change.
    // Require complete, unique physical IDs before opening a context.
    const char* mask=cuda?"CUDA_VISIBLE_DEVICES":"ROCR_VISIBLE_DEVICES";
    const char* value=cuda?"GPU-01010101-0101-0101-0101-010101010101":"GPU-1111111111111111";
    setenv("SLURM_JOB_ID","55",1);setenv(mask,value,1);
    int prior=state(5); assert(probe().empty());assert(prior==state(5));
    setenv("NF_TEST_ONE","1",1);auto allocated=probe(); assert(allocated.size()==1);
    compare<float>(run,allocated[0].id,Precision::single);
    assert(refused([&](){compare<double>(run,id,Precision::dbl);}));
    unsetenv(mask);unsetenv("NF_TEST_ONE");unsetenv("SLURM_JOB_ID");
}
}
int main(){
    check_rusticl_visibility();
    void* lib=dlopen("libnf_vendor_fixture.so",RTLD_NOW); assert(lib);
    auto state=reinterpret_cast<int(*)(int)>(dlsym(lib,"nf_mock_counters"));assert(state);
    check_provider(true,state);check_provider(false,state);
    assert(state(0)==0 && state(1)==0 && state(2)==0 && state(3)==0);
    void* other=dlopen("libnf_global_hip.so",RTLD_NOW|RTLD_GLOBAL); assert(other);
    assert(hip_devices().empty() && cuda_devices().size()==2);
    dlclose(other);
    dlclose(lib);
    std::cout<<"PASS cuBLAS/rocBLAS ABI fixtures: rectangular FP32/FP64, precision modes, full-mask UUID selection, failure cleanup and context restoration.\n";
}
