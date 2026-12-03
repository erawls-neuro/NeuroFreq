// Linux ABI fixtures for allocation tests only. These libraries never compute or time an operation.
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#ifdef NF_TEST_HSA
struct Agent { std::uint64_t handle; };
extern "C" {
unsigned hsa_init() { return 0; }
unsigned hsa_shut_down() { return 0; }
unsigned hsa_iterate_agents(unsigned (*visit)(Agent,void*),void* data) {
    unsigned status=visit({0},data);  // CPU
    if(!status) status=visit({3},data);
    if(!status && std::getenv("NF_TWO_HSA")) status=visit({1},data);
    return status;
}
unsigned hsa_agent_get_info(Agent a,unsigned key,void* p) {
    switch(key) {
    case 17: *static_cast<unsigned*>(p)=a.handle?1:0; return 0;
    case 0: std::strcpy(static_cast<char*>(p),std::getenv("NF_PARTITIONED")?"gfx942":"gfx90a"); return 0;
    case 0xa011: std::snprintf(static_cast<char*>(p),21,"GPU-%016llx",static_cast<unsigned long long>(a.handle)); return 0;
    case 0xa00f: *static_cast<unsigned*>(p)=std::getenv("NF_DOMAIN_MISMATCH")?8:7; return 0;
    case 0xa006: *static_cast<unsigned*>(p)=unsigned(a.handle<<8); return 0;
    case 0xa015: *static_cast<std::uint64_t*>(p)=std::getenv("NF_BAD_FREE")?12000:6000; return 0;
    default:return 1;
    }
}
}
#else
template<class T> int property(T value,std::size_t size,void* out,std::size_t* actual) {
    if(actual) *actual=sizeof(value);
    if(out) { if(size<sizeof(value)) return -30; std::memcpy(out,&value,sizeof(value)); }
    return 0;
}
int bytes(const void* src,std::size_t n,std::size_t size,void* out,std::size_t* actual) {
    if(actual) *actual=n;
    if(out) { if(size<n) return -30; std::memcpy(out,src,n); }
    return 0;
}
extern "C" {
int clGetPlatformIDs(unsigned,void** platforms,unsigned* count) {
    if(count) *count=1;
    if(platforms) *platforms=reinterpret_cast<void*>(1);
    return 0;
}
int clGetPlatformInfo(void*,unsigned,std::size_t size,void* out,std::size_t* actual) {
    return bytes("fixture",8,size,out,actual);
}
int clGetDeviceIDs(void*,std::uint64_t,unsigned,void** devices,unsigned* count) {
    if(count) *count=3;
    if(devices) for(std::uintptr_t i=0;i<3;++i) devices[i]=reinterpret_cast<void*>(i+1);
    return 0;
}
int clGetDeviceInfo(void* dev,unsigned key,std::size_t size,void* out,std::size_t* actual) {
    unsigned i=static_cast<unsigned>(reinterpret_cast<std::uintptr_t>(dev));
    unsigned bus=std::getenv("NF_DUPLICATE_PCI") && i==2 ? 3 : i;
    unsigned pci[4]={7,bus,0,0};
    const char* ext=std::getenv("NF_NO_PCI")?"":"cl_khr_pci_bus_info";
    switch(key) {
    case 0x1030:return bytes(ext,std::strlen(ext)+1,size,out,actual);
    case 0x1001:return property(std::getenv("NF_WRONG_VENDOR")?0x10deu:0x1002u,size,out,actual);
    case 0x410f:return bytes(pci,sizeof(pci),size,out,actual);
    case 0x101f:return property(std::uint64_t(10000),size,out,actual);
    default:return -30;
    }
}
void* clCreateContext(void*,unsigned,void*const* devices,void*,void*,int* code) {
    FILE* log=std::fopen(std::getenv("NF_CONTEXT_LOG"),"a");
    if(!log) std::abort();
    std::fprintf(log,"%zu\n",static_cast<std::size_t>(reinterpret_cast<std::uintptr_t>(*devices)));
    std::fclose(log);
    *code=-33;
    return nullptr;
}
// The worker resolves these symbols during loading. These tests exercise
// enumeration and the context boundary only, so reaching one is a failure.
#define UNUSED(n) void cl##n(){ std::abort(); }
UNUSED(CreateCommandQueue) UNUSED(CreateBuffer) UNUSED(CreateProgramWithSource) UNUSED(BuildProgram)
UNUSED(GetProgramBuildInfo) UNUSED(CreateKernel) UNUSED(SetKernelArg) UNUSED(EnqueueNDRangeKernel)
UNUSED(EnqueueWriteBuffer) UNUSED(EnqueueReadBuffer) UNUSED(EnqueueCopyBuffer)
UNUSED(ReleaseContext) UNUSED(ReleaseCommandQueue) UNUSED(ReleaseMemObject) UNUSED(ReleaseProgram) UNUSED(ReleaseKernel)
}
#endif
