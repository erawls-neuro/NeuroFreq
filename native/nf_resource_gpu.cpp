// NeuroFreq's standalone resource probe and compute worker. OpenCL 1.2 uses
// a dynamically loaded ABI. An optional macOS Metal backend shares the CLI.
#include "nf_compute_protocol.hpp"
#include <algorithm>
#include <chrono>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#define API __stdcall
#else
#include <dlfcn.h>
#define API
#endif

namespace nf {
using U = std::uint32_t;
using I = std::int32_t;
using UL = std::uint64_t;
struct Platform_; using Platform = Platform_*;
struct Device_; using Device = Device_*;
struct Context_; using Context = Context_*;
struct Queue_; using Queue = Queue_*;
struct Mem_; using Mem = Mem_*;
struct Program_; using Program = Program_*;
struct Kernel_; using Kernel = Kernel_*;
struct Event_; using Event = Event_*;
using ContextError = void (API *)(const char*, const void*, std::size_t, void*);
using BuildNotice = void (API *)(Program, void*);

// Khronos OpenCL host ABI. Core 1.2 calls only. A missing ICD is a normal probe result.
struct Runtime {
#ifdef _WIN32
    HMODULE lib = nullptr;
    void* symbol(const char* name) { return reinterpret_cast<void*>(GetProcAddress(lib,name)); }
#else
    void* lib = nullptr;
    void* symbol(const char* name) { return dlsym(lib,name); }
#endif
#define DECL(result,name,...) using name##Fn = result (API *)(__VA_ARGS__); name##Fn name = nullptr;
    DECL(I,GetPlatformIDs,U,Platform*,U*)
    DECL(I,GetPlatformInfo,Platform,U,std::size_t,void*,std::size_t*)
    DECL(I,GetDeviceIDs,Platform,UL,U,Device*,U*)
    DECL(I,GetDeviceInfo,Device,U,std::size_t,void*,std::size_t*)
    DECL(Context,CreateContext,const std::intptr_t*,U,const Device*,ContextError,void*,I*)
    DECL(Queue,CreateCommandQueue,Context,Device,UL,I*)
    DECL(Mem,CreateBuffer,Context,UL,std::size_t,void*,I*)
    DECL(Program,CreateProgramWithSource,Context,U,const char**,const std::size_t*,I*)
    DECL(I,BuildProgram,Program,U,const Device*,const char*,BuildNotice,void*)
    DECL(I,GetProgramBuildInfo,Program,Device,U,std::size_t,void*,std::size_t*)
    DECL(Kernel,CreateKernel,Program,const char*,I*)
    DECL(I,SetKernelArg,Kernel,U,std::size_t,const void*)
    DECL(I,EnqueueNDRangeKernel,Queue,Kernel,U,const std::size_t*,const std::size_t*,const std::size_t*,U,const Event*,Event*)
    DECL(I,EnqueueWriteBuffer,Queue,Mem,U,std::size_t,std::size_t,const void*,U,const Event*,Event*)
    DECL(I,EnqueueReadBuffer,Queue,Mem,U,std::size_t,std::size_t,void*,U,const Event*,Event*)
    DECL(I,EnqueueCopyBuffer,Queue,Mem,Mem,std::size_t,std::size_t,std::size_t,U,const Event*,Event*)
    DECL(I,ReleaseContext,Context)
    DECL(I,ReleaseCommandQueue,Queue)
    DECL(I,ReleaseMemObject,Mem)
    DECL(I,ReleaseProgram,Program)
    DECL(I,ReleaseKernel,Kernel)
#undef DECL
    bool load() {
#ifdef _WIN32
        lib = LoadLibraryExW(L"OpenCL.dll",nullptr,0x00000800U); // LOAD_LIBRARY_SEARCH_SYSTEM32
#elif defined(__APPLE__)
        lib = dlopen("/System/Library/Frameworks/OpenCL.framework/OpenCL",RTLD_LAZY|RTLD_LOCAL);
#else
        lib = dlopen("libOpenCL.so.1",RTLD_LAZY|RTLD_LOCAL);
#endif
        if (!lib) return false;
#define BIND(name) name = reinterpret_cast<name##Fn>(symbol("cl" #name)); if (!name) return false
        BIND(GetPlatformIDs); BIND(GetPlatformInfo); BIND(GetDeviceIDs); BIND(GetDeviceInfo);
        BIND(CreateContext); BIND(CreateCommandQueue); BIND(CreateBuffer); BIND(CreateProgramWithSource);
        BIND(BuildProgram); BIND(GetProgramBuildInfo); BIND(CreateKernel); BIND(SetKernelArg);
        BIND(EnqueueNDRangeKernel); BIND(EnqueueWriteBuffer); BIND(EnqueueReadBuffer); BIND(EnqueueCopyBuffer);
        BIND(ReleaseContext); BIND(ReleaseCommandQueue); BIND(ReleaseMemObject); BIND(ReleaseProgram); BIND(ReleaseKernel);
#undef BIND
        return true;
    }
    ~Runtime() {
#ifdef _WIN32
        if (lib) FreeLibrary(lib);
#else
        if (lib) dlclose(lib);
#endif
    }
};
void check(I code,const char* where) {
    if (code) throw std::runtime_error(std::string(where)+" returned OpenCL error "+std::to_string(code));
}
std::string quote(const std::string& s) {
    std::ostringstream o; o<<'"';
    for (unsigned char c:s) {
        if (c=='"' || c=='\\') o<<'\\'<<c;
        else if (c<32) o<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<unsigned(c)<<std::dec;
        else o<<c;
    }
    o<<'"'; return o.str();
}
std::string nullable(const std::string& s) { return s.empty()?"null":quote(s); }
std::string lower(std::string s) {
    for (char& c:s) c=static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}
bool extension(const std::string& list,const char* key) {
    return (" "+list+" ").find(std::string(" ")+key+" ")!=std::string::npos;
}
std::string join(const std::vector<std::string>& x) {
    std::ostringstream out;
    for (std::size_t i=0;i<x.size();++i) { if(i) out<<','; out<<x[i]; }
    return out.str();
}
void result(const char* status,const std::string& message,const std::vector<std::string>& devices={},
            const std::vector<std::string>& measurements={}) {
    std::cout<<"{\"schemaVersion\":1,\"status\":"<<quote(status)<<",\"message\":"<<quote(message)
             <<",\"devices\":["<<join(devices)<<"],\"measurements\":["<<join(measurements)<<"]}\n";
}
std::string hexId(const std::string& value) {
    UL h=14695981039346656037ULL;
    for (unsigned char b:value) { h^=b; h*=1099511628211ULL; }
    std::ostringstream out; out<<std::hex<<std::setw(16)<<std::setfill('0')<<h; return out.str();
}
std::string uuidText(const unsigned char* b) {
    std::ostringstream out; out<<std::hex<<std::setfill('0');
    for (int i=0;i<16;++i) { if(i==4 || i==6 || i==8 || i==10) out<<'-'; out<<std::setw(2)<<unsigned(b[i]); }
    return out.str();
}
bool parseMask(const std::string& input,std::set<std::string>& ids) {
    std::istringstream list(input); std::string raw;
    if(input.empty() || input.back()==',') return false;
    while(std::getline(list,raw,',')) {
        raw=lower(raw);
        if(raw.size()!=40 || raw.substr(0,4)!="gpu-") return false;
        std::string uuid=raw.substr(4);
        for(std::size_t i=0;i<uuid.size();++i) {
            bool hyphen=i==8 || i==13 || i==18 || i==23;
            if(hyphen ? uuid[i]!='-' : !std::isxdigit(static_cast<unsigned char>(uuid[i]))) return false;
        }
        if(uuid=="00000000-0000-0000-0000-000000000000" || !ids.insert(uuid).second) return false;
    }
    return !ids.empty();
}
struct AmdIdentity {
    std::string rocrUuid,architecture;
    UL available=0;
    bool hasAvailable=false;
};
struct Visibility {
    bool deny=false;
    std::set<std::string> allowed;
    std::map<std::string,AmdIdentity> amdByPci;
    std::map<std::string,std::string> legacyPciToUuid;
    std::string reason;
};
bool ordinalCount(const std::string& text,std::size_t& count) {
    if(text.empty() || text.back()==',') return false;
    std::set<std::string> unique; std::istringstream input(text); std::string token;
    while(std::getline(input,token,',')) {
        if(token.empty() || token.size()>5 || (token.size()>1 && token[0]=='0') ||
           token.find_first_not_of("0123456789")!=std::string::npos || !unique.insert(token).second) return false;
    }
    count=unique.size();
    return count>0 && count<=256;
}
// CUDA ordinals in a Slurm process may differ from PCI order and OpenCL order.
// The process-visible CUDA Driver view is the authority. OpenCL gets no contexts
// until its independent hardware IDs reproduce that entire set.
struct CudaDriver {
#ifdef _WIN32
    HMODULE lib=LoadLibraryExW(L"nvcuda.dll",nullptr,0x00000800U);
    void* sym(const char* n) { return lib?reinterpret_cast<void*>(GetProcAddress(lib,n)):nullptr; }
    ~CudaDriver() { if(lib) FreeLibrary(lib); }
#elif defined(__APPLE__)
    void* sym(const char*) { return nullptr; }
#else
    void* lib=dlopen("libcuda.so.1",RTLD_LAZY|RTLD_LOCAL);
    void* sym(const char* n) { return lib?dlsym(lib,n):nullptr; }
    ~CudaDriver() { if(lib) dlclose(lib); }
#endif
};
bool resolveCudaOrdinals(Visibility& v,std::size_t expected) {
    CudaDriver lib;
    using Init=I(API*)(U); using Count=I(API*)(int*); using Get=I(API*)(int*,int);
    using Uuid=I(API*)(void*,int); using Pci=I(API*)(char*,int,int);
    using Attr=I(API*)(int*,int,int);
    auto init=reinterpret_cast<Init>(lib.sym("cuInit"));
    auto count=reinterpret_cast<Count>(lib.sym("cuDeviceGetCount"));
    auto get=reinterpret_cast<Get>(lib.sym("cuDeviceGet"));
    auto uuidV2=reinterpret_cast<Uuid>(lib.sym("cuDeviceGetUuid_v2"));
    auto uuidV1=reinterpret_cast<Uuid>(lib.sym("cuDeviceGetUuid"));
    auto pci=reinterpret_cast<Pci>(lib.sym("cuDeviceGetPCIBusId"));
    auto attr=reinterpret_cast<Attr>(lib.sym("cuDeviceGetAttribute"));
    int n=0;
    if(!init || !count || !get || !attr || init(0) || count(&n) || n!=static_cast<int>(expected)) return false;
    for(int i=0;i<n;++i) {
        int dev=0,major=0;
        if(get(&dev,i) || attr(&major,75,dev) || major<=0) return false; // CUDA CC major
        // v2 reports MIG instance UUIDs; never accept the older physical-GPU
        // UUID or a PCI-only match on hardware capable of partitioning.
        Uuid uuid=uuidV2?uuidV2:(major<8?uuidV1:nullptr);
        unsigned char raw[16]={}; char bdf[32]={};
        if(!uuid || uuid(raw,dev) || !std::any_of(raw,raw+16,[](unsigned char x){return x!=0;})) return false;
        if(major>=8 && uuidV1) {
            unsigned char parent[16]={};
            if(uuidV1(parent,dev) || std::memcmp(raw,parent,sizeof(parent))!=0) return false;
        }
        std::string id=uuidText(raw);
        if(!v.allowed.insert(id).second) return false;
        if(major<8 && pci && !pci(bdf,sizeof(bdf),dev)) {
            bdf[sizeof(bdf)-1]='\0';
            if(!v.legacyPciToUuid.emplace(lower(bdf),id).second) return false;
        }
    }
    return true;
}
bool rocrId(const std::string& s) {
    return s.size()==20 && s.compare(0,4,"gpu-")==0 &&
           s.find_first_not_of("0123456789abcdef",4)==std::string::npos &&
           s.substr(4)!="0000000000000000";
}
#ifdef __linux__
struct HsaAgent { UL handle; };
using HsaInfo = U(*)(HsaAgent,U,void*);
struct AmdProbe {
    Visibility& view;
    HsaInfo info;
    std::set<std::string> seen;
};
U visitHsaAgent(HsaAgent agent,void* data) {
    // The HSA C callback must not propagate a C++ exception across the shared library.
    try {
        auto& probe=*static_cast<AmdProbe*>(data);
        U type=0;
        if(probe.info(agent,17,&type)) return 1;   // HSA_AGENT_INFO_DEVICE
        if(type!=1) return 0;                     // HSA_DEVICE_TYPE_GPU
        char name[64]={},uuid[21]={};
        U domain=0,bdf=0;
        if(probe.info(agent,0,name) || probe.info(agent,0xa011,uuid) ||
           probe.info(agent,0xa00f,&domain) || probe.info(agent,0xa006,&bdf) ||
           domain>65535 || bdf>65535 || !std::memchr(uuid,0,sizeof(uuid)) || !std::memchr(name,0,sizeof(name)))
            return 1;
        AmdIdentity item;
        item.rocrUuid=lower(uuid); item.architecture=name;
        // MI100 and MI200 lack spatial partitioning. A physical PCI function
        // alone cannot authorize a particular partition on newer CDNA devices.
        if((item.architecture!="gfx908" && item.architecture!="gfx90a") ||
           !rocrId(item.rocrUuid) || !probe.view.allowed.count(item.rocrUuid) ||
           !probe.seen.insert(item.rocrUuid).second) return 1;
        item.hasAvailable=probe.info(agent,0xa015,&item.available)==0;
        char pci[24];
        std::snprintf(pci,sizeof(pci),"%04x:%02x:%02x.%x",domain,bdf>>8,(bdf>>3)&31,bdf&7);
        return probe.view.amdByPci.emplace(pci,item).second?0:1;
    } catch(...) { return 1; }
}
#endif
bool resolveAmdMask(const std::string& text,Visibility& v) {
#ifdef __linux__
    if(text.empty() || text.back()==',') return false;
    std::istringstream tokens(text); std::string id;
    while(std::getline(tokens,id,',')) {
        id=lower(id);
        if(!rocrId(id) || !v.allowed.insert(id).second) return false;
    }
    // ROCr itself must see exactly the specified UUID set. OpenCL must then
    // confirm each full domain:bus:device.function before any context creation.
    void* lib=dlopen("libhsa-runtime64.so.1",RTLD_LAZY|RTLD_LOCAL);
    if(!lib) return false;
    using Control=U(*)();
    using Iterate=U(*)(U(*)(HsaAgent,void*),void*);
    auto init=reinterpret_cast<Control>(dlsym(lib,"hsa_init"));
    auto shutdown=reinterpret_cast<Control>(dlsym(lib,"hsa_shut_down"));
    auto iterate=reinterpret_cast<Iterate>(dlsym(lib,"hsa_iterate_agents"));
    auto info=reinterpret_cast<HsaInfo>(dlsym(lib,"hsa_agent_get_info"));
    bool okay=false;
    if(init && shutdown && iterate && info && init()==0) {
        AmdProbe probe={v,info,{}};
        okay=iterate(visitHsaAgent,&probe)==0 && probe.seen==v.allowed && !v.allowed.empty();
        if(shutdown()) okay=false;
    }
    dlclose(lib);
    return okay;
#else
    (void)text; (void)v;
    return false;
#endif
}
Visibility visibility() {
    Visibility v;
    for (const char* k:{"PBS_JOBID","LSB_JOBID","JOB_ID","FLUX_JOB_ID","FLUX_URI","COBALT_JOBID",
                         "HIP_VISIBLE_DEVICES","GPU_DEVICE_ORDINAL","OPENCL_VISIBLE_DEVICES",
                         "ZE_AFFINITY_MASK","ONEAPI_DEVICE_SELECTOR","HSA_VISIBLE_DEVICES","CUDA_DEVICE_ORDINAL",
                         "OCL_VISIBLE_DEVICES","SYCL_DEVICE_FILTER","GPU_VISIBLE_DEVICES","GGML_VK_VISIBLE_DEVICES"}) {
        if(std::getenv(k)) { v.deny=true; v.reason=std::string("Cannot verify OpenCL device allocation for ")+k; return v; }
    }
    bool slurm=std::getenv("SLURM_JOB_ID") || std::getenv("SLURM_JOBID");
    const char* cuda=std::getenv("CUDA_VISIBLE_DEVICES");
    const char* container=std::getenv("NVIDIA_VISIBLE_DEVICES");
    const char* amd=std::getenv("ROCR_VISIBLE_DEVICES");
    if(amd) {
        if(!slurm || cuda || container || !resolveAmdMask(amd,v)) {
            v.deny=true; v.reason="Could not verify an exclusive Slurm ROCr UUID allocation on unpartitioned AMD hardware";
        }
        return v;
    }
    if(!slurm && !cuda && (!container || std::string(container)=="all") && !std::getenv("SLURM_STEP_ID") && !std::getenv("SLURM_STEPID") && !std::getenv("SLURM_JOB_GPUS") &&
       !std::getenv("SLURM_STEP_GPUS")) return v;
    if(!slurm || !cuda || !*cuda) {
        v.deny=true; v.reason="Cannot verify allocation without a Slurm CUDA visibility mask"; return v;
    }
    std::set<std::string> mask;
    if(parseMask(cuda,mask)) v.allowed=mask;
    else {
        std::size_t num=0;
        if(!ordinalCount(cuda,num) || !resolveCudaOrdinals(v,num)) {
            v.deny=true; v.reason="Could not resolve the Slurm CUDA visibility mask to unique hardware identities"; return v;
        }
    }
    if(container && std::string(container)!="all") {
        std::set<std::string> other;
        if(!parseMask(container,other) || !std::includes(other.begin(),other.end(),v.allowed.begin(),v.allowed.end())) {
            v.deny=true; v.reason="Conflicting NVIDIA container allocation"; return v;
        }
    }
    return v;
}

template<class F,class H> std::string infoString(F get,H obj,U key) {
    std::size_t n=0;
    if(get(obj,key,0,nullptr,&n) || n==0 || n>1024*1024) return "";
    std::vector<char> buf(n);
    if(get(obj,key,n,buf.data(),nullptr)) return "";
    return std::string(buf.begin(),std::find(buf.begin(),buf.end(),'\0'));
}
template<class T> bool deviceValue(Runtime& rt,Device d,U key,T& value) {
    std::size_t got=0;
    return rt.GetDeviceInfo(d,key,sizeof(value),&value,&got)==0 && got==sizeof(value);
}
template<class T> std::string deviceNumber(Runtime& rt,Device d,U key) {
    T x=0;
    return deviceValue(rt,d,key,x)?std::to_string(x):"null";
}
struct Card {
    Device device; std::string id,uuid,pci,name,vendor,platform,driver,arch,idSource,extensions;
    bool fp64=false, fp64Known=false;
    AmdIdentity amd;
};
std::vector<Card> inventory(Runtime& rt,const Visibility& view) {
    U count=0; I rc=rt.GetPlatformIDs(0,nullptr,&count);
    if(rc==-1001 || (!rc && !count)) return {}; // CL_PLATFORM_NOT_FOUND_KHR
    check(rc,"clGetPlatformIDs");
    std::vector<Platform> platforms(count);
    check(rt.GetPlatformIDs(count,platforms.data(),nullptr),"clGetPlatformIDs");
    std::vector<Card> cards;
    std::set<std::string> ids,matchedAmd;
    for(Platform p:platforms) {
        U n=0; rc=rt.GetDeviceIDs(p,4,0,nullptr,&n); // CL_DEVICE_TYPE_GPU, explicitly exclude CPU OpenCL
        if(rc==-1 || (!rc && !n)) continue; // CL_DEVICE_NOT_FOUND
        check(rc,"clGetDeviceIDs");
        std::vector<Device> devs(n); check(rt.GetDeviceIDs(p,4,n,devs.data(),nullptr),"clGetDeviceIDs");
        for(Device d:devs) {
            Card c; c.device=d;
            c.extensions=infoString(rt.GetDeviceInfo,d,0x1030);
            U vendorId=0; deviceValue(rt,d,0x1001,vendorId);
            unsigned char uuid[16]={}; std::size_t bytes=0;
            if(extension(c.extensions,"cl_khr_device_uuid") &&
               !rt.GetDeviceInfo(d,0x106a,sizeof(uuid),uuid,&bytes) && bytes==sizeof(uuid) &&
               std::any_of(uuid,uuid+16,[](unsigned char x){return x!=0;})) c.uuid=uuidText(uuid);
            if(!view.allowed.empty() && vendorId!=(view.amdByPci.empty()?0x10deu:0x1002u)) continue;
            U pci[4]={}; bytes=0;
            if(extension(c.extensions,"cl_khr_pci_bus_info") && !rt.GetDeviceInfo(d,0x410f,sizeof(pci),pci,&bytes) &&
               bytes==sizeof(pci) && pci[0]<=65535 && pci[1]<=255 && pci[2]<=31 && pci[3]<=7) {
                char addr[24]; std::snprintf(addr,sizeof(addr),"%04x:%02x:%02x.%x",pci[0],pci[1],pci[2],pci[3]); c.pci=addr;
            }
            if(c.pci.empty() && vendorId==0x10de && extension(c.extensions,"cl_nv_device_attribute_query")) {
                U domain=0,bus=0,slot=0;
                // All fields are required. Omitting a missing domain could match a different card.
                if(deviceValue(rt,d,0x4008,bus) && deviceValue(rt,d,0x4009,slot) &&
                   deviceValue(rt,d,0x400a,domain) && domain<=65535 && bus<=255 && slot<=255) {
                    char addr[24]; std::snprintf(addr,sizeof(addr),"%04x:%02x:%02x.%x",domain,bus,slot>>3,slot&7);
                    c.pci=addr;
                }
            }
            if(!view.amdByPci.empty()) {
                auto auth=view.amdByPci.find(c.pci);
                if(auth==view.amdByPci.end()) continue;
                c.amd=auth->second;
                if(!matchedAmd.insert(c.amd.rocrUuid).second) return {};
                c.arch=c.amd.architecture;
            } else if(!view.allowed.empty()) {
                if(c.uuid.empty()) {
                    auto auth=view.legacyPciToUuid.find(c.pci);
                    if(auth!=view.legacyPciToUuid.end()) c.uuid=auth->second;
                }
                if(!view.allowed.count(c.uuid)) continue;
            }
            c.platform=infoString(rt.GetPlatformInfo,p,0x0902); c.name=infoString(rt.GetDeviceInfo,d,0x102b);
            c.vendor=infoString(rt.GetDeviceInfo,d,0x102c); c.driver=infoString(rt.GetDeviceInfo,d,0x102d);
            U major=0,minor=0;
            if(vendorId==0x10de && extension(c.extensions,"cl_nv_device_attribute_query") &&
               deviceValue(rt,d,0x4000,major) && deviceValue(rt,d,0x4001,minor))
                c.arch="sm_"+std::to_string(major)+std::to_string(minor);
            UL cfg=0; c.fp64Known=deviceValue(rt,d,0x1032,cfg);
            c.fp64=cfg!=0 || extension(c.extensions,"cl_khr_fp64") || extension(c.extensions,"cl_amd_fp64");
            if(c.fp64) c.fp64Known=true;
            if(!c.uuid.empty()) {
                std::string compact=c.uuid; compact.erase(std::remove(compact.begin(),compact.end(),'-'),compact.end());
                c.id="opencl-uuid-"+compact; c.idSource="device-uuid";
            } else if(!c.pci.empty()) { c.id="opencl-pci-"+c.pci; c.idSource="pci-address"; }
            else { c.id="opencl-model-"+hexId(c.platform+"\n"+c.vendor+"\n"+c.name); c.idSource="model-and-enumeration"; }
            if(c.idSource=="model-and-enumeration") {
                std::string base=c.id; unsigned i=1; while(ids.count(c.id)) c.id=base+"-"+std::to_string(++i);
            } else if(ids.count(c.id)) continue; // multiple ICDs reporting the same physical adapter
            ids.insert(c.id); cards.push_back(c);
        }
    }
    return cards;
}
std::string describe(Runtime& rt,const Card& c) {
    U shared=0; bool known=deviceValue(rt,c.device,0x1035,shared);
    UL total=0; bool haveTotal=deviceValue(rt,c.device,0x101f,total);
    bool haveFree=c.amd.hasAvailable && haveTotal && c.amd.available<=total;
    std::ostringstream o;
    o<<"{\"id\":"<<quote(c.id)<<",\"idSource\":"<<quote(c.idSource)<<",\"name\":"<<nullable(c.name)
     <<",\"vendor\":"<<nullable(c.vendor)<<",\"architecture\":"<<nullable(c.arch)
     <<",\"backend\":\"opencl\",\"executionOps\":[\"permute\",\"gemm\"],\"platform\":"<<nullable(c.platform)<<",\"driver\":"<<nullable(c.driver)
     <<",\"uuid\":"<<nullable(c.uuid)<<",\"pciBusId\":"<<nullable(c.pci)
     <<",\"rocrUuid\":"<<nullable(c.amd.rocrUuid)<<",\"totalBytes\":"<<(haveTotal?std::to_string(total):"null")
     <<",\"freeBytes\":"<<(haveFree?std::to_string(c.amd.available):"null")
     <<",\"recommendedAvailableBytes\":null,\"memoryDomain\":"<<(known?quote(shared?"shared":"device"):"null")
     <<",\"maxAllocationBytes\":"<<deviceNumber<UL>(rt,c.device,0x1010)
     <<",\"computeUnits\":"<<deviceNumber<U>(rt,c.device,0x1002)
     <<",\"coresFP32\":null,\"coresFP64\":null,\"coresTensor\":null,\"fp64\":"
     <<(c.fp64?"true":(c.fp64Known?"false":"null"))<<'}'; return o.str();
}

template<class T> struct Handle {
    T handle;
    using Release = I (API *)(T);
    Release release;
    Handle(T h, Release f, I status,const char* where): handle(h), release(f) {
        check(status,where);
        if(!h) throw std::runtime_error(std::string(where)+" returned a null object");
    }
    ~Handle() { release(handle); }
    Handle(const Handle&)=delete;
    Handle& operator=(const Handle&)=delete;
};
// Keep creation separate from error checks: argument evaluation order is unspecified in C++11.
template<class H,class Make,class Free> std::unique_ptr<Handle<H>> acquire(Make make,Free release,const char* label) {
    I status=0; H obj=make(&status);
    return std::unique_ptr<Handle<H>>(new Handle<H>(obj,release,status,label));
}
struct Session {
    Runtime& rt;
    Device device;
    std::unique_ptr<Handle<Context>> context;
    std::unique_ptr<Handle<Queue>> queue;
    Session(Runtime& api,Device dev): rt(api), device(dev) {
        context=acquire<Context>([&](I* e){return rt.CreateContext(nullptr,1,&device,nullptr,nullptr,e);},
                                 rt.ReleaseContext,"clCreateContext");
        queue=acquire<Queue>([&](I* e){return rt.CreateCommandQueue(context->handle,device,0,e);},
                             rt.ReleaseCommandQueue,"clCreateCommandQueue");
    }
    std::unique_ptr<Handle<Mem>> buffer(std::size_t size) {
        return acquire<Mem>([&](I* e){return rt.CreateBuffer(context->handle,1,size,nullptr,e);},
                            rt.ReleaseMemObject,"clCreateBuffer");
    }
};
std::string kernelSource(const Card& c,bool fp64) {
    std::string s;
    if(fp64 && extension(c.extensions,"cl_khr_fp64")) s="#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n";
    else if(fp64 && extension(c.extensions,"cl_amd_fp64")) s="#pragma OPENCL EXTENSION cl_amd_fp64 : enable\n";
    s+=std::string("typedef ")+(fp64?"double":"float")+" scalar;\n";
    s+=R"CL(
__kernel void gemm(__global const scalar* a, __global const scalar* b,
                   __global scalar* out, const uint n) {
    const uint row = get_global_id(0);
    const uint col = get_global_id(1);
    scalar value = (scalar)0;
    for (uint k=0; k<n; ++k)
        value += a[row+k*n] * b[k+col*n];
    out[row+col*n] = value;
}
)CL";
    return s;
}
struct CompiledKernel {
    std::unique_ptr<Handle<Program>> program;
    std::unique_ptr<Handle<Kernel>> kernel;
    CompiledKernel(Session& s,const std::string& source,const char* entry) {
        const char* input=source.c_str();
        program=acquire<Program>([&](I* e){return s.rt.CreateProgramWithSource(s.context->handle,1,&input,nullptr,e);},
                                 s.rt.ReleaseProgram,"clCreateProgramWithSource");
        I rc=s.rt.BuildProgram(program->handle,1,&s.device,nullptr,nullptr,nullptr);
        if(rc) {
            std::size_t n=0;
            s.rt.GetProgramBuildInfo(program->handle,s.device,0x1183,0,nullptr,&n);
            std::vector<char> log(n && n<=16384?n:0);
            std::string detail;
            if(!log.empty() && !s.rt.GetProgramBuildInfo(program->handle,s.device,0x1183,log.size(),log.data(),nullptr))
                detail.assign(log.begin(),std::find(log.begin(),log.end(),'\0'));
            throw std::runtime_error("clBuildProgram ("+std::to_string(rc)+"): "+detail);
        }
        kernel=acquire<Kernel>([&](I* e){return s.rt.CreateKernel(program->handle,entry,e);},
                               s.rt.ReleaseKernel,"clCreateKernel");
    }
};
struct Sample {
    double seconds=0;
    bool timed=false,correct=false;
    std::string error;
};
template<class T> Sample runCase(Session& s,const Card& c,bool gemm,U n) {
    Runtime& rt=s.rt;
    std::size_t count=gemm?std::size_t(n)*n:n;
    std::size_t bytes=count*sizeof(T);
    std::vector<T> a(count),b(gemm?count:0),output(count),reference(count);
    for(std::size_t k=0;k<count;++k) {
        a[k]=T(int((k*17+3)%31)-15)/T(16);
        if(gemm) b[k]=T(int((k*29+7)%37)-18)/T(16);
    }
    if(!gemm) {
        // Include unchanged bit patterns that a numerical equality test would miss.
        static const std::uint32_t edges32[] = {0u,0x80000000u,0x7f800000u,0xff800000u,
                                                0x7fc01234u,1u,0x80000001u,0xbf800000u};
        static const std::uint64_t edges64[] = {0u,0x8000000000000000ULL,0x7ff0000000000000ULL,
                                                0xfff0000000000000ULL,0x7ff8000000001234ULL,1u,
                                                0x8000000000000001ULL,0xbff0000000000000ULL};
        const void* bits=sizeof(T)==4?static_cast<const void*>(edges32):static_cast<const void*>(edges64);
        std::memcpy(a.data(),bits,8*sizeof(T));
    }
    if(gemm) {
        // Dyadic inputs have exact products and exact sums in either native type for n<=256.
        for(U col=0;col<n;++col) for(U row=0;row<n;++row) {
            double v=0;
            for(U k=0;k<n;++k) v+=double(a[row+k*n])*double(b[k+col*n]);
            reference[row+col*n]=T(v);
        }
    } else std::memcpy(reference.data(),a.data(),bytes);
    auto da=s.buffer(bytes); auto dc=s.buffer(bytes);
    std::unique_ptr<Handle<Mem>> db;
    std::unique_ptr<CompiledKernel> matmul;
    if(gemm) {
        db=s.buffer(bytes);
        matmul.reset(new CompiledKernel(s,kernelSource(c,sizeof(T)==sizeof(double)),"gemm"));
        Kernel kernel=matmul->kernel->handle;
        check(rt.SetKernelArg(kernel,0,sizeof(Mem),&da->handle),"clSetKernelArg A");
        check(rt.SetKernelArg(kernel,1,sizeof(Mem),&db->handle),"clSetKernelArg B");
        check(rt.SetKernelArg(kernel,2,sizeof(Mem),&dc->handle),"clSetKernelArg output");
        check(rt.SetKernelArg(kernel,3,sizeof(n),&n),"clSetKernelArg n");
    }
    std::size_t shape[2]={n,n};
    std::vector<double> times; Sample sample;
    for(int rep=0;rep<6;++rep) {
        // Every run checks freshly poisoned device output (outside timed region).
        // A partial/no-op kernel or copy must not pass by reusing the preceding result.
        std::fill(output.begin(),output.end(),std::numeric_limits<T>::quiet_NaN());
        check(rt.EnqueueWriteBuffer(s.queue->handle,dc->handle,1,0,bytes,output.data(),0,nullptr,nullptr),"poison output");
        auto t0=std::chrono::steady_clock::now();
        check(rt.EnqueueWriteBuffer(s.queue->handle,da->handle,1,0,bytes,a.data(),0,nullptr,nullptr),"upload A");
        if(gemm) {
            check(rt.EnqueueWriteBuffer(s.queue->handle,db->handle,1,0,bytes,b.data(),0,nullptr,nullptr),"upload B");
            check(rt.EnqueueNDRangeKernel(s.queue->handle,matmul->kernel->handle,2,nullptr,shape,nullptr,0,nullptr,nullptr),
                  "clEnqueueNDRangeKernel");
        } else {
            check(rt.EnqueueCopyBuffer(s.queue->handle,da->handle,dc->handle,0,0,bytes,0,nullptr,nullptr),"clEnqueueCopyBuffer");
        }
        check(rt.EnqueueReadBuffer(s.queue->handle,dc->handle,1,0,bytes,output.data(),0,nullptr,nullptr),"download output");
        auto t1=std::chrono::steady_clock::now();
        if(gemm ? !std::equal(output.begin(),output.end(),reference.begin()) :
                  std::memcmp(output.data(),reference.data(),bytes)!=0) {
            sample.error="Output disagrees with the independent host reference"; return sample;
        }
        if(rep>0) times.push_back(std::chrono::duration<double>(t1-t0).count());
    }
    std::sort(times.begin(),times.end()); sample.seconds=times[times.size()/2]; sample.correct=true;
    sample.timed=sample.seconds>0;
    if(!sample.timed) sample.error="Clock resolution was insufficient";
    return sample;
}
std::vector<std::string> benchmark(Runtime& rt,const Card& c,bool& failed) {
    std::vector<std::string> rows;
    std::unique_ptr<Session> s; std::string initError;
    try { s.reset(new Session(rt,c.device)); } catch(const std::exception& e) { initError=e.what(); }
    for(int fp=0;fp<=1;++fp) for(bool gemm:{false,true}) {
        if(gemm && fp && !c.fp64) continue; // 8-byte copies require no FP64 arithmetic
        const U sizes[3]={gemm?32u:4096u,gemm?96u:65536u,gemm?256u:1048576u};
        for(U n:sizes) {
            Sample sample;
            try {
                if(!s) throw std::runtime_error(initError);
                sample=fp?runCase<double>(*s,c,gemm,n):runCase<float>(*s,c,gemm,n);
            } catch(const std::exception& e) { sample.error=e.what(); }
            failed|=!sample.correct || !sample.timed;
            std::ostringstream o;
            o<<"{\"id\":"<<quote(c.id)<<",\"operation\":"<<quote(gemm?"gemm":"copy")
             <<",\"byteCopy\":"<<(gemm?"false":"true")<<",\"precision\":"<<quote(fp?"double":"single")<<",\"n\":"<<n<<",\"seconds\":";
            if(sample.timed) o<<std::setprecision(12)<<sample.seconds; else o<<"null";
            o<<",\"correct\":"<<(sample.correct?"true":"false")<<",\"scope\":\"host-to-host\",\"repetitions\":5,\"message\":"
             <<quote(sample.error)<<'}'; rows.push_back(o.str());
        }
    }
    return rows;
}
// One work item writes exactly one record. Vector word loads preserve all bit
// patterns (including NaN payloads and complex real/imaginary signed zero).
// The permutation is the MATLAB convention: output dimension d = input
// dimension order[d]. GPU execution performs no floating-point conversions.
std::string permutationKernel(U width) {
    const char* record=width==1?"uchar":width==2?"ushort":width==4?"uint":width==8?"uint2":"uint4";
    return std::string("typedef ")+record+" record;\n"+R"CL(
__kernel void nf_permute(__global const record* in,__global record* out,
                         __constant const uint* strides,uint rank) {
    uint destination=(uint)get_global_id(0), remaining=destination, source=0;
    for(uint d=rank;d>0;--d) {
        uint stride=strides[d-1], coordinate=remaining/stride;
        remaining-=coordinate*stride;
        source+=coordinate*strides[16+d-1];
    }
    out[destination]=in[source];
}
)CL";
}

// Rectangular, column-major C = A*B. Each workgroup cooperatively loads
// two 8x8 tiles. The zero padding only fills the inactive edge of a tile;
// the final iteration accumulates exactly K legitimate products in K order.
std::string rectangularKernel(const Card& c,bool fp64) {
    std::string src;
    if(fp64 && extension(c.extensions,"cl_khr_fp64")) src="#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n";
    else if(fp64 && extension(c.extensions,"cl_amd_fp64")) src="#pragma OPENCL EXTENSION cl_amd_fp64 : enable\n";
    src+=std::string("typedef ")+(fp64?"double":"float")+" real;\n";
    return src+R"CL(
__kernel void nf_gemm(__global const real* A,__global const real* B,
                      __global real* C,uint M,uint N,uint K) {
    uint row=get_global_id(0),col=get_global_id(1);
    uint x=get_local_id(0),y=get_local_id(1);
    __local real a[8][8], b[8][8];
    real value=(real)0;
    for(uint q=0;q<K;q+=8) {
        a[y][x]=(row<M && q+y<K)?A[row+(q+y)*M]:(real)0;
        b[y][x]=(col<N && q+x<K)?B[q+x+col*K]:(real)0;
        barrier(CLK_LOCAL_MEM_FENCE);
        for(uint t=0;t<min(8u,K-q);++t) value+=a[t][x]*b[y][t];
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    if(row<M && col<N) C[row+col*M]=value;
}
)CL";
}

void executeOpenCL(Runtime& rt,const Card& card,const Job& j) {
    if(j.operation=="gemm" && j.precision=="double" && !card.fp64)
        throw std::runtime_error("This OpenCL device has no known FP64 arithmetic");
    U endian=0; const U one=1;
    if(!deviceValue(rt,card.device,0x1026,endian) || (endian!=0)!=(*reinterpret_cast<const unsigned char*>(&one)==1))
        throw std::runtime_error("Device and host endianness must match");
    UL maxBuffer=0,total=0;
    if(!deviceValue(rt,card.device,0x1010,maxBuffer) || !deviceValue(rt,card.device,0x101f,total) ||
       std::max({j.bytesA,j.bytesB,j.bytesOut})>maxBuffer ||
       UL(j.bytesA)+j.bytesB+j.bytesOut+128>total)
        throw std::runtime_error("Device buffer limits cannot accommodate the request");

    Session s(rt,card.device);
    auto a=s.buffer(j.bytesA), out=s.buffer(j.bytesOut);
    std::unique_ptr<Handle<Mem>> b, strides;
    auto upload=[&](Mem dest,const void* data,std::size_t count) {
        check(rt.EnqueueWriteBuffer(s.queue->handle,dest,1,0,count,data,0,nullptr,nullptr),"Upload array");
    };
    // Release each host input after synchronous upload; the caller's transfer
    // scratch is bounded by the larger of one input or the output.
    upload(a->handle,readArray(j.inputA,j.bytesA).data(),j.bytesA);
    if(j.operation=="permute" && j.identity) {
        check(rt.EnqueueCopyBuffer(s.queue->handle,a->handle,out->handle,0,0,j.bytesOut,0,nullptr,nullptr),"Device copy");
    } else {
        bool reorder=j.operation=="permute";
        CompiledKernel program(s,reorder?permutationKernel(j.width):rectangularKernel(card,j.precision=="double"),
                               reorder?"nf_permute":"nf_gemm");
        auto arg=[&](U i,std::size_t size,const void* ptr) {
            check(rt.SetKernelArg(program.kernel->handle,i,size,ptr),"Set compute argument");
        };
        arg(0,sizeof(Mem),&a->handle);
        std::size_t global[2]={j.count,1},local[2]={8,8};
        if(reorder) {
            std::array<U,32> descriptor{};
            std::copy(j.outputStride.begin(),j.outputStride.end(),descriptor.begin());
            std::copy(j.mappedInputStride.begin(),j.mappedInputStride.end(),descriptor.begin()+16);
            strides=s.buffer(sizeof(descriptor));
            upload(strides->handle,descriptor.data(),sizeof(descriptor));
            arg(1,sizeof(Mem),&out->handle); arg(2,sizeof(Mem),&strides->handle); arg(3,sizeof(U),&j.axes);
        } else {
            b=s.buffer(j.bytesB); upload(b->handle,readArray(j.inputB,j.bytesB).data(),j.bytesB);
            arg(1,sizeof(Mem),&b->handle); arg(2,sizeof(Mem),&out->handle);
            arg(3,sizeof(U),&j.m); arg(4,sizeof(U),&j.n); arg(5,sizeof(U),&j.k);
            global[0]=(std::size_t(j.m)+7)/8*8; global[1]=(std::size_t(j.n)+7)/8*8;
        }
        check(rt.EnqueueNDRangeKernel(s.queue->handle,program.kernel->handle,reorder?1:2,nullptr,global,
                                      reorder?nullptr:local,0,nullptr,nullptr),"Dispatch compute kernel");
    }
    std::vector<unsigned char> output(j.bytesOut);
    check(rt.EnqueueReadBuffer(s.queue->handle,out->handle,1,0,output.size(),output.data(),0,nullptr,nullptr),"Download result");
    publishArray(j.output,output.data(),output.size());
}

int mainImpl(int argc,char** argv) {
    if(argc<2) throw std::runtime_error("Expected probe, free, bench, or execute");
    std::string command=argv[1],target;
    bool execute=command=="execute";
    Job job;
    if(execute) { job=parseJob(argc,argv); target=argv[3]; }
    else {
        if(command!="probe" && command!="free" && command!="bench") throw std::runtime_error("Unknown command");
        if(argc!=2 && argc!=4) throw std::runtime_error("Expected probe|free|bench [--device ID]");
        if(argc==4) {
            if(std::string(argv[2])!="--device" || !*argv[3]) throw std::runtime_error("Expected --device ID");
            target=argv[3];
        }
    }
    Visibility view=visibility();
    if(view.deny) { result("restricted",view.reason); return execute?1:0; }
    if(execute) {
        // Reject inconsistent metadata before allocating any device buffers.
        // Upload rechecks the same file in case a concurrent writer changed it.
        openArray(job.inputA,job.bytesA);
        if(job.bytesB) openArray(job.inputB,job.bytesB);
    }
    std::vector<std::string> output,timings;
    bool failed=false,matched=false;
#ifdef NF_HAVE_METAL
    // Metal exposes host devices; use it only when the process has unrestricted
    // visibility. A restricted job must use a separately authorized provider.
    if(view.allowed.empty() && (target.empty() || target.find("metal-registry-")==0)) {
        auto found=metalInventory(target);
        if(!found.empty()) {
            output.insert(output.end(),found.begin(),found.end());
            if(execute) executeMetal(target,job);
            matched=true;
        }
    }
#endif
    Runtime rt;
    bool haveOpenCL=rt.load();
    if(haveOpenCL && (target.empty() || target.find("metal-registry-")!=0)) {
        std::vector<Card> cards;
        try { cards=inventory(rt,view); }
        catch(const std::exception& e) {
            // A defective OpenCL ICD should not hide separately enumerated
            // Metal hardware. Restricted jobs never enter the Metal branch.
            if(output.empty()) throw;
            std::cerr<<"OpenCL inventory failed: "<<e.what()<<'\n';
        }
        if(!view.allowed.empty()) {
            std::set<std::string> seen;
            for(const Card& c:cards) seen.insert(view.amdByPci.empty()?c.uuid:c.amd.rocrUuid);
            if(seen!=view.allowed) {
                result("restricted","Could not independently match every allocated GPU identity"); return execute?1:0;
            }
        }
        for(const Card& c:cards) {
            if(!target.empty() && target!=c.id && lower(target)!=c.amd.rocrUuid &&
               (c.uuid.empty() || lower(target)!="gpu-"+c.uuid)) continue;
            if(execute) {
                if(c.idSource=="model-and-enumeration")
                    throw std::runtime_error("Requested device lacks a stable identity");
                executeOpenCL(rt,c,job);
            }
            output.push_back(describe(rt,c)); matched=true;
            if(command=="bench") {
                auto rows=benchmark(rt,c,failed); timings.insert(timings.end(),rows.begin(),rows.end());
            }
        }
    }
    if(!matched) {
        if(!target.empty()) throw std::runtime_error("Selected device ID did not match the eligible inventory");
        result(haveOpenCL?"no-gpu":"unavailable",haveOpenCL?"No eligible GPU devices found":"No GPU provider is available");
        return execute?1:0;
    }
    result(failed?"partial":"ok",failed?"One or more measurements failed; inspect individual rows":"",output,timings);
    return 0;
}
}
int main(int argc,char** argv) {
    try { return nf::mainImpl(argc,argv); }
    catch(const std::exception& e) { nf::result("error",e.what()); return 1; }
}
