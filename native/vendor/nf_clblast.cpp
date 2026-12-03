// Dense, column-major GEMM through CLBlast's public C ABI. OpenCL owns the
// context, transfers and queue. NF supplies no OpenCL kernel or compiler flags.
#include "nf_vendor.hpp"
#include "nf_dynlib.hpp"
#include "nf_visibility.hpp"
#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>
#ifdef __linux__
#include <dirent.h>
#endif

namespace nfvendor {
namespace {
using U = std::uint32_t;
using I = std::int32_t;
using UL = std::uint64_t;
#ifdef _WIN32
#define NF_CL_CALL __stdcall
#else
#define NF_CL_CALL
#endif
// Opaque handles have the same ABI as the Khronos C header. This translation
// unit can be built on a host with neither an OpenCL SDK nor a BLAS SDK.
enum Info : U {
    platformVersion=0x0901, platformName=0x0902, vendorId=0x1001,
    computeUnitCount=0x1002, maxBuffer=0x1010, globalMemory=0x101f,
    littleEndian=0x1026, deviceAvailable=0x1027, compilerAvailable=0x1028,
    deviceName=0x102b, deviceVendor=0x102c, driverVersion=0x102d, deviceVersion=0x102f,
    deviceExtensions=0x1030, doubleConfig=0x1032, hostUnifiedMemory=0x1035,
    deviceUUID=0x106a, contextPlatform=0x1084, amdTopology=0x4037, amdFreeKiB=0x4039,
    pciBusInfo=0x410f, nvMajor=0x4000, nvMinor=0x4001,
    nvBus=0x4008, nvSlot=0x4009, nvDomain=0x400a
};
constexpr UL memReadWrite=1, memReadOnly=4, memCopyHost=32;
struct _platform; using Platform = _platform*;
struct _device; using Card = _device*;
struct _context; using Context = _context*;
struct _queue; using Queue = _queue*;
struct _buffer; using Buffer = _buffer*;
struct _event; using Event = _event*;
using Notify = void(NF_CL_CALL*)(const char*,const void*,std::size_t,void*);
using GetPlatforms = I(NF_CL_CALL*)(U,Platform*,U*);
using GetPlatformInfo = I(NF_CL_CALL*)(Platform,U,std::size_t,void*,std::size_t*);
using GetDevices = I(NF_CL_CALL*)(Platform,UL,U,Card*,U*);
using GetInfo = I(NF_CL_CALL*)(Card,U,std::size_t,void*,std::size_t*);
using CreateContext = Context(NF_CL_CALL*)(const std::intptr_t*,U,const Card*,Notify,void*,I*);
using CreateQueue = Queue(NF_CL_CALL*)(Context,Card,UL,I*);
using CreateBuffer = Buffer(NF_CL_CALL*)(Context,UL,std::size_t,void*,I*);
using Read = I(NF_CL_CALL*)(Queue,Buffer,U,std::size_t,std::size_t,void*,U,const Event*,Event*);
template<class T> using Release = I(NF_CL_CALL*)(T);
// CLBlast C entry points use the host compiler's default calling convention.
template<class T> using Product = int(*)(int,int,int,std::size_t,std::size_t,std::size_t,T,
    Buffer,std::size_t,std::size_t,Buffer,std::size_t,std::size_t,T,Buffer,std::size_t,std::size_t,Queue*,Event*);
using ScratchSize = int(*)(int,int,int,std::size_t,std::size_t,std::size_t,
    std::size_t,std::size_t,std::size_t,std::size_t,std::size_t,std::size_t,Queue*,std::size_t*);
constexpr int columnMajor = 102, noTranspose = 111;

template<class H> struct Lease {
    H object; Release<H> release;
    Lease(H object_,Release<H> release_) : object(object_),release(release_) {}
    Lease(const Lease&)=delete;
    Lease& operator=(const Lease&)=delete;
    ~Lease() { if (object) release(object); }
};

// CLBlast keys compiled programs by OpenCL context. Reuse a context/queue
// for each selected device for the MEX lifetime rather than accumulating
// new CLBlast cache entries on every multiplication. Matrix buffers remain
// local to one blocking call. Discovery and allocation checks still rerun.
struct Session {
    Lease<Context> context;
    Lease<Queue> queue;
    Session(Context c,Queue q,Release<Context> rc,Release<Queue> rq)
        :context(c,rc),queue(q,rq) {}
};

struct Api {
#ifdef _WIN32
    Library cl{"OpenCL.dll"}, blas{"clblast.dll","CLBlast.dll","libclblast.dll"};
#elif defined(__APPLE__)
    Library cl{"/System/Library/Frameworks/OpenCL.framework/OpenCL"}, blas{"libclblast.1.dylib","libclblast.dylib"};
#else
    Library cl{"libOpenCL.so.1","libOpenCL.so"}, blas{"libclblast.so.1","libclblast.so"};
#endif
    GetPlatforms platforms=cl.get<GetPlatforms>("clGetPlatformIDs");
    GetPlatformInfo platformInfo=cl.get<GetPlatformInfo>("clGetPlatformInfo");
    GetDevices devices=cl.get<GetDevices>("clGetDeviceIDs");
    GetInfo info=cl.get<GetInfo>("clGetDeviceInfo");
    CreateContext context=cl.get<CreateContext>("clCreateContext");
    CreateQueue queue=cl.get<CreateQueue>("clCreateCommandQueue");
    CreateBuffer buffer=cl.get<CreateBuffer>("clCreateBuffer");
    Read read=cl.get<Read>("clEnqueueReadBuffer");
    Release<Context> releaseContext=cl.get<Release<Context>>("clReleaseContext");
    Release<Queue> releaseQueue=cl.get<Release<Queue>>("clReleaseCommandQueue");
    Release<Buffer> releaseBuffer=cl.get<Release<Buffer>>("clReleaseMemObject");
    Product<float> sgemm=blas.get<Product<float>>("CLBlastSgemm");
    Product<double> dgemm=blas.get<Product<double>>("CLBlastDgemm");
    ScratchSize sbytes=blas.get<ScratchSize>("CLBlastSGemmTempBufferSize");
    ScratchSize dbytes=blas.get<ScratchSize>("CLBlastDGemmTempBufferSize");
    std::map<Card,std::unique_ptr<Session>> sessions;
    Session& open(Platform platform,Card card) {
        auto previous=sessions.find(card);
        if (previous!=sessions.end()) return *previous->second;
        const std::intptr_t properties[]={contextPlatform,reinterpret_cast<std::intptr_t>(platform),0};
        I status=0;
        Lease<Context> c(context(properties,1,&card,nullptr,nullptr,&status),releaseContext);
        if (status || !c.object) throw std::runtime_error("CLBlast OpenCL context creation failed");
        Lease<Queue> q(queue(c.object,card,0,&status),releaseQueue);
        if (status || !q.object) throw std::runtime_error("CLBlast OpenCL queue creation failed");
        std::unique_ptr<Session> created(new Session(c.object,q.object,releaseContext,releaseQueue));
        c.object=nullptr; q.object=nullptr;
        return *sessions.emplace(card,std::move(created)).first->second;
    }
    bool ready() const {
#ifndef _WIN32
        // Queue and memory handles must belong to the ICD used by CLBlast.
        // A site BLAS linked to a different loader cannot consume our handles.
        if (blas.get<CreateBuffer>("clCreateBuffer")!=buffer ||
            blas.get<GetInfo>("clGetDeviceInfo")!=info) return false;
#endif
        return platforms && platformInfo && devices && info && context && queue && buffer && read &&
               releaseContext && releaseBuffer && releaseQueue && sgemm && sbytes;
    }
};

void checked(int status,const char* call) {
    if (status) throw std::runtime_error(std::string(call)+" returned "+std::to_string(status));
}

template<class T> bool property(Api& api,Card d,U key,T& result) {
    std::size_t size=0;
    return api.info(d,key,sizeof(T),&result,&size)==0 && size==sizeof(T);
}

template<class F,class H> std::string textProperty(F query,H h,U key) {
    std::size_t size=0;
    if (query(h,key,0,nullptr,&size) || size==0 || size>1024*1024) return {};
    std::vector<char> data(size);
    if (query(h,key,size,data.data(),nullptr)) return {};
    return std::string(data.begin(),std::find(data.begin(),data.end(),'\0'));
}

bool has(const std::string& extensions,const char* extension) {
    return (" "+extensions+" ").find(" "+std::string(extension)+" ") != std::string::npos;
}

std::string pciAddress(U domain,U bus,U device,U function) {
    if (domain>65535 || bus>255 || device>31 || function>7) return {};
    char out[20];
    std::snprintf(out,sizeof(out),"%04x:%02x:%02x.%x",domain,bus,device,function);
    return out;
}

// Legacy vendor extensions may omit the PCI domain. On Linux resolve it
// only when sysfs reports one matching vendor and complete bus:device.function.
std::string linuxDomain(U bus,U device,U function,U expectedVendor) {
#ifdef __linux__
    const char* tree="/sys/bus/pci/devices";
    using Directory=std::unique_ptr<DIR,int(*)(DIR*)>;
    Directory dir(opendir(tree),closedir);
    std::string found;
    while (dir) {
        dirent* entry=readdir(dir.get());
        if (!entry) break;
        U dom=0,b=0,d=0,f=0; char extra;
        if (std::sscanf(entry->d_name,"%x:%x:%x.%x%c",&dom,&b,&d,&f,&extra)!=4 ||
            b!=bus || d!=device || f!=function) continue;
        std::ifstream vendor(std::string(tree)+"/"+entry->d_name+"/vendor");
        unsigned vid=0;
        if (!(vendor>>std::hex>>vid) || vid!=expectedVendor) continue;
        if (!found.empty()) return {};
        found=pciAddress(dom,b,d,f);
    }
    return found;
#else
    (void)bus; (void)device; (void)function; (void)expectedVendor;
    return {};
#endif
}

void identity(Api& api,Card d,const std::string& ext,U vid,Device& v) {
    std::array<unsigned char,16> uuid{};
    if (has(ext,"cl_khr_device_uuid") && property(api,d,deviceUUID,uuid) &&
        std::any_of(uuid.begin(),uuid.end(),[](unsigned char c){ return c!=0; })) {
        const char hex[]="0123456789abcdef";
        for (std::size_t i=0;i<uuid.size();++i) {
            if (i==4 || i==6 || i==8 || i==10) v.uuid.push_back('-');
            v.uuid.push_back(hex[uuid[i]>>4]); v.uuid.push_back(hex[uuid[i]&15]);
        }
    }
    std::array<U,4> pci{};
    if (has(ext,"cl_khr_pci_bus_info") && property(api,d,pciBusInfo,pci))
        v.pciBusId=pciAddress(pci[0],pci[1],pci[2],pci[3]);
    if (v.pciBusId.empty() && vid==0x1002 && has(ext,"cl_amd_device_attribute_query")) {
        std::array<unsigned char,24> topo{}; U type=0;
        if (property(api,d,amdTopology,topo)) {
            std::memcpy(&type,topo.data(),sizeof(type));
            if (type==1) v.pciBusId=linuxDomain(topo[21],topo[22],topo[23],vid);
        }
    }
    if (vid==0x10de && has(ext,"cl_nv_device_attribute_query")) {
        U major=0,minor=0,bus=0,slot=0,domain=0;
        if (property(api,d,nvMajor,major) && property(api,d,nvMinor,minor) && major) {
            v.computeCapability=std::to_string(major)+"."+std::to_string(minor);
            v.architecture="sm_"+std::to_string(major)+std::to_string(minor);
        }
        if (v.pciBusId.empty() && property(api,d,nvBus,bus) && property(api,d,nvSlot,slot) &&
            bus<=255 && slot<=255) {
            if (property(api,d,nvDomain,domain)) v.pciBusId=pciAddress(domain,bus,slot>>3,slot&7);
            else v.pciBusId=linuxDomain(bus,slot>>3,slot&7,vid);
        }
    }
    if (!v.uuid.empty()) {
        v.id="clblast-uuid-"+v.uuid; v.idSource="device-uuid";
    } else if (!v.pciBusId.empty()) {
        v.id="clblast-pci-"+v.pciBusId; v.idSource="pci-address";
    }
}

void memory(Api& api,Card d,const std::string& ext,U vid,Device& v) {
    UL total=0,limit=0; U shared=0;
    if (property(api,d,globalMemory,total)) v.totalBytes=static_cast<double>(total);
    if (property(api,d,maxBuffer,limit)) v.maxAllocationBytes=static_cast<double>(limit);
    if (property(api,d,hostUnifiedMemory,shared)) v.memoryDomain=shared?"shared":"device";
    if (vid!=0x1002 || !std::isfinite(v.totalBytes)) return;
    // AMD's extension reports free KiB. Some drivers return two size_t
    // values. ROCm documents the second as the largest free block.
    std::array<std::size_t,2> kib{};
    std::size_t len=0;
    if (has(ext,"cl_amd_device_attribute_query") && api.info(d,amdFreeKiB,0,nullptr,&len)==0 &&
        (len==sizeof(std::size_t) || len==sizeof(kib)) &&
        api.info(d,amdFreeKiB,len,kib.data(),nullptr)==0 && kib[0]<=total/1024) {
        v.freeBytes=static_cast<double>(kib[0])*1024.0;
        if (len==sizeof(kib) && kib[1]<=kib[0] && std::isfinite(v.maxAllocationBytes))
            v.maxAllocationBytes=std::min(v.maxAllocationBytes,static_cast<double>(kib[1])*1024.0);
    }
#ifdef __linux__
    // VRAM driver counters describe discrete local memory. Use a complete
    // PCI address and corroborate the OpenCL allocation domain first.
    if (!v.pciBusId.empty() && v.memoryDomain=="device") {
        const std::string path="/sys/bus/pci/devices/"+v.pciBusId+"/mem_info_vram_";
        std::ifstream t(path+"total"),u(path+"used");
        UL physical=0,used=0;
        if ((t>>physical) && (u>>used) && physical>0 && used<=physical) {
            double free=static_cast<double>(std::min<UL>(total,physical-used));
            v.freeBytes=std::isfinite(v.freeBytes)?std::min(free,v.freeBytes):free;
        }
    }
#endif
}

struct Found { Device descriptor; Platform platform; Card card; };
std::vector<Found> enumerate(Api& api) {
    // CLBlast appends this environment string directly to OpenCL compiler
    // options. Math-changing flags would change the qualified precision.
    const char* overrideOptions=std::getenv("CLBLAST_BUILD_OPTIONS");
    if (!api.ready() || allocation_restricted() || (overrideOptions && *overrideOptions)) return {};
    U n=0;
    I status=api.platforms(0,nullptr,&n);
    if (status==-1001 || !n) return {}; // no registered ICD
    checked(status,"clGetPlatformIDs"); if (n>4096) return {};
    std::vector<Platform> ps(n);
    checked(api.platforms(n,ps.data(),nullptr),"clGetPlatformIDs");
    std::string library=api.blas.identity("CLBlastSgemm");
    if (library.empty()) return {};
    const std::string abi=library+"; "+api.cl.identity("clGetPlatformIDs");
    std::vector<Found> out;
    for (Platform p:ps) {
#ifdef NF_CLBLAST_TEST_POCL_CPU
        const UL type=2; // CL_DEVICE_TYPE_CPU, isolated unit-test binary only
        if (textProperty(api.platformInfo,p,platformName)!="Portable Computing Language") continue;
#else
        const UL type=4; // CL_DEVICE_TYPE_GPU
#endif
        n=0; status=api.devices(p,type,0,nullptr,&n);
        if (status==-1 || !n) continue;
        checked(status,"clGetDeviceIDs"); if (n>4096) continue;
        std::vector<Card> cards(n);
        checked(api.devices(p,type,n,cards.data(),nullptr),"clGetDeviceIDs");
        for (Card d:cards) {
            U vid=0,units=0,little=0,available=0,compiler=0;
            const std::uint16_t host=1;
            if (!property(api,d,littleEndian,little) || little!=*reinterpret_cast<const unsigned char*>(&host) ||
                !property(api,d,deviceAvailable,available) || !available || !property(api,d,compilerAvailable,compiler) || !compiler) continue;
            property(api,d,vendorId,vid);
            std::string ext=textProperty(api.info,d,deviceExtensions);
            Device v; v.backend="clblast"; v.platform=textProperty(api.platformInfo,p,platformName);
            v.name=textProperty(api.info,d,deviceName); v.vendor=textProperty(api.info,d,deviceVendor);
            v.driver=textProperty(api.info,d,driverVersion);
            v.library=abi+"; "+textProperty(api.platformInfo,p,platformVersion)+"; "+textProperty(api.info,d,deviceVersion);
            UL fp64=0; v.fp64Known=property(api,d,doubleConfig,fp64);
            v.fp64=(fp64 || has(ext,"cl_khr_fp64") || has(ext,"cl_amd_fp64")) && api.dgemm && api.dbytes;
            v.fp64Known=v.fp64Known || v.fp64;
            if (property(api,d,computeUnitCount,units)) v.computeUnits=units;
            identity(api,d,ext,vid,v);
            memory(api,d,ext,vid,v);
#ifdef NF_CLBLAST_TEST_POCL_CPU
            // Only this separately compiled fixture exposes a PoCL CPU and
            // substitutes a fixed allowance for the unavailable driver counter.
            v.id="clblast-test-pocl-cpu"; v.uuid="12345678-1234-1234-1234-123456789abc"; v.idSource="test-only"; v.freeBytes=std::min(v.totalBytes,268435456.0);
#endif
            if (!v.id.empty()) out.push_back({v,p,d});
        }
    }
    // More than one ICD may export the same physical identity. Keep a
    // candidate only if the row resolves uniquely again at dispatch time.
    std::map<std::string,unsigned> counts;
    for (const auto& x:out) ++counts[x.descriptor.id];
    out.erase(std::remove_if(out.begin(),out.end(),[&](const Found& x){return counts[x.descriptor.id]!=1;}),out.end());
    return out;
}

template<class T> void run(Api& api,const Found& device,const Gemm& job,Product<T> product,ScratchSize scratch) {
    const auto m=job.m,n=job.n,k=job.k;
    // CLBlast's public size_t dimensions feed signed 32-bit indexing in its
    // generated kernels. Enforce that bound before any product can overflow.
    if (!m || !n || !k || m>INT_MAX/k || k>INT_MAX/n || m>INT_MAX/n ||
        m*k>SIZE_MAX/sizeof(T) || k*n>SIZE_MAX/sizeof(T) || m*n>SIZE_MAX/sizeof(T))
        throw std::runtime_error("CLBlast index range exceeded");
    const auto aBytes=m*k*sizeof(T), bBytes=k*n*sizeof(T), cBytes=m*n*sizeof(T);
    I status=0;
    Session& session=api.open(device.platform,device.card);
    Context context=session.context.object; Queue queue=session.queue.object;
    std::size_t scratchBytes=0;
    checked(scratch(columnMajor,noTranspose,noTranspose,m,n,k,0,m,0,k,0,m,&queue,&scratchBytes),"CLBlastGemmTempBufferSize");
    if (scratchBytes/sizeof(T)>INT_MAX)
        throw std::runtime_error("Padded CLBlast workspace exceeds the kernel index range");
    const Device& v=device.descriptor;
    const double peak=static_cast<double>(aBytes)+bBytes+cBytes+scratchBytes;
    const auto largest=std::max(std::max(aBytes,bBytes),std::max(cBytes,scratchBytes));
    if (!std::isfinite(v.maxAllocationBytes) || largest>v.maxAllocationBytes ||
        !std::isfinite(v.totalBytes) || peak>v.totalBytes || (!std::isfinite(job.budgetBytes) && !std::isfinite(v.freeBytes)) ||
        (std::isfinite(v.freeBytes) && peak>v.freeBytes) || peak>job.budgetBytes)
        throw std::runtime_error("CLBlast operands and library workspace exceed verified capacity");
    // COPY_HOST_PTR completes each initialization before returning. The
    // queue is in order, so a blocking read observes the completed GEMM.
    Lease<Buffer> a(api.buffer(context,memReadOnly|memCopyHost,aBytes,const_cast<void*>(job.a),&status),api.releaseBuffer);
    checked(status,"clCreateBuffer(A)");
    Lease<Buffer> b(api.buffer(context,memReadOnly|memCopyHost,bBytes,const_cast<void*>(job.b),&status),api.releaseBuffer);
    checked(status,"clCreateBuffer(B)");
    Lease<Buffer> c(api.buffer(context,memReadWrite,cBytes,nullptr,&status),api.releaseBuffer);
    checked(status,"clCreateBuffer(C)");
    checked(product(columnMajor,noTranspose,noTranspose,m,n,k,T(1),a.object,0,m,b.object,0,k,T(0),
                    c.object,0,m,&queue,nullptr),"CLBlastGemm");
    checked(api.read(queue,c.object,1,0,cBytes,job.c,0,nullptr,nullptr),"clEnqueueReadBuffer");
}
// CLBlast caches driver-generated programs per context. Keep the library
// mapped for the MEX module's lifetime, including command cleanup on error.
Api& runtime() { static Api api; return api; }
} // namespace

std::vector<Device> cl_devices() {
    if (allocation_restricted()) return {};
    std::vector<Device> devices;
    for (const auto& item:enumerate(runtime())) devices.push_back(item.descriptor);
    return devices;
}
void cl_gemm(const std::string& id,const Gemm& job) {
    if (allocation_restricted()) throw std::runtime_error("CLBlast allocation is restricted");
    Api& api=runtime();
    for (const auto& item:enumerate(api)) {
        if (item.descriptor.id!=id) continue;
        if (job.precision==Precision::single) run(api,item,job,api.sgemm,api.sbytes);
        else if (item.descriptor.fp64) run(api,item,job,api.dgemm,api.dbytes);
        else throw std::runtime_error("Selected CLBlast device lacks FP64");
        return;
    }
    throw std::runtime_error("Selected CLBlast device is unavailable");
}
} // namespace nfvendor
