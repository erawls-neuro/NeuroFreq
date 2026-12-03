// Shared CUDA and HIP driver access for independently loaded numerical libraries.
#ifndef NF_GPU_RUNTIME_HPP
#define NF_GPU_RUNTIME_HPP
#include "nf_vendor.hpp"
#include "nf_dynlib.hpp"
#include "nf_visibility.hpp"
#include <algorithm>
#include <cctype>
#include <climits>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>

#if defined(_WIN32)
#define NF_GPU_CALL __stdcall
#else
#define NF_GPU_CALL
#endif

namespace nfvendor { namespace gpu {
typedef int Status;
typedef void* Handle;
typedef std::uint64_t CUaddress; // CUdeviceptr on supported 64-bit targets.
struct Uuid { unsigned char bytes[16]; };

inline void check(Status code, const char* operation) {
    if (code != 0)
        throw std::runtime_error(std::string(operation) + " returned status " + std::to_string(code));
}

inline std::string hex_bytes(const Uuid& id, bool hyphens) {
    std::ostringstream out;
    out << std::hex << std::setfill('0');
    for (unsigned i=0; i<16; ++i) {
        if (hyphens && (i==4 || i==6 || i==8 || i==10)) out << '-';
        out << std::setw(2) << unsigned(id.bytes[i]);
    }
    return out.str();
}

inline bool nonzero(const Uuid& id) {
    return std::any_of(id.bytes,id.bytes+16,[](unsigned char c){return c!=0;});
}

template<class Api>
class Buffer {
    Api& api;
public:
    typename Api::Address value{};
    Buffer(Api& a,std::size_t bytes):api(a) { check(api.alloc(&value,bytes),"allocate matrix"); }
    ~Buffer() { if(value) api.free(value); }
    Buffer(const Buffer&)=delete;
    Buffer& operator=(const Buffer&)=delete;
    void* pointer() const { return reinterpret_cast<void*>(value); }
};

inline std::size_t matrix_bytes(std::size_t a,std::size_t b,std::size_t width) {
    if (!a || !b || a>INT_MAX || b>INT_MAX ||
        a>std::numeric_limits<std::size_t>::max()/width/b)
        throw std::runtime_error("Invalid dimensions or byte count for vendor numerical operation");
    return a*b*width;
}

template<class T> using Fn0 = Status (NF_GPU_CALL *)(T*);
using Count = Fn0<int>;
using Attribute = Status (NF_GPU_CALL *)(int*,int,int);
using Name = Status (NF_GPU_CALL *)(char*,int,int);
using UUID = Status (NF_GPU_CALL *)(Uuid*,int);
using Mem = Status (NF_GPU_CALL *)(std::size_t*,std::size_t*);
using DeviceIndex = Status (NF_GPU_CALL *)(int*,int);

struct Cuda {
    using Address=CUaddress;
#if defined(_WIN32)
    Library driver{"nvcuda.dll"};
#else
    Library driver{"libcuda.so.1"};
#endif
    Status (NF_GPU_CALL *init)(unsigned)=driver.get<decltype(init)>("cuInit");
    Count count=driver.get<Count>("cuDeviceGetCount"), version=driver.get<Count>("cuDriverGetVersion");
    int visible_count() const {
        int n=0;
        return init && count && !init(0) && !count(&n) && n>0 && n<=256 ? n : 0;
    }
    // Do not import the numerical toolkit merely because its files are
    // installed. Ask the driver whether this process sees a CUDA device.
    const int deviceCount=visible_count();
    Library lib;
    explicit Cuda(std::initializer_list<const char*> names)
        :lib(deviceCount>0 ? names : std::initializer_list<const char*>{}) {
        if(!release) release=driver.get<decltype(release)>("cuDevicePrimaryCtxRelease");
    }
    DeviceIndex get=driver.get<DeviceIndex>("cuDeviceGet");
    Attribute attr=driver.get<Attribute>("cuDeviceGetAttribute");
    Name name=driver.get<Name>("cuDeviceGetName"),pci=driver.get<Name>("cuDeviceGetPCIBusId");
    UUID uuid=driver.get<UUID>("cuDeviceGetUuid_v2"), oldUuid=driver.get<UUID>("cuDeviceGetUuid");
    Status (NF_GPU_CALL *retain)(Handle*,int)=driver.get<decltype(retain)>("cuDevicePrimaryCtxRetain");
    Status (NF_GPU_CALL *release)(int)=driver.get<decltype(release)>("cuDevicePrimaryCtxRelease_v2");
    Status (NF_GPU_CALL *push)(Handle)=driver.get<decltype(push)>("cuCtxPushCurrent_v2");
    Status (NF_GPU_CALL *pop)(Handle*)=driver.get<decltype(pop)>("cuCtxPopCurrent_v2");
    Mem memory=driver.get<Mem>("cuMemGetInfo_v2");
    Status (NF_GPU_CALL *alloc)(Address*,std::size_t)=driver.get<decltype(alloc)>("cuMemAlloc_v2");
    Status (NF_GPU_CALL *free)(Address)=driver.get<decltype(free)>("cuMemFree_v2");
    Status (NF_GPU_CALL *upload)(Address,const void*,std::size_t)=driver.get<decltype(upload)>("cuMemcpyHtoD_v2");
    Status (NF_GPU_CALL *download)(void*,Address,std::size_t)=driver.get<decltype(download)>("cuMemcpyDtoH_v2");
    bool ready() const {
        return sizeof(void*)==8 && init && count && version && get && attr && name && (uuid || oldUuid) &&
               retain && release && push && pop && memory && alloc && free && upload && download && lib;
    }
    struct Scope {
        Cuda& a; int device;
        Scope(Cuda& api,int d):a(api),device(d){
            Handle ctx=nullptr;
            check(a.retain(&ctx,device),"retain CUDA primary context");
            int s=a.push(ctx);
            if(s){a.release(device);check(s,"push CUDA context");}
        }
        ~Scope(){Handle popped=nullptr; a.pop(&popped); a.release(device);}
    };
};

#ifdef _WIN32
// The loaded PE import table contains the actual runtime addresses selected
// by the Windows loader. Acquiring the module by address avoids accidentally
// mixing allocations from two coinstalled HIP toolkits. If the numerical library has no
// identifiable ordinary HIP import (e.g. a statically linked build), decline.
inline HMODULE imported_runtime(HMODULE imageModule,const char* symbol,std::initializer_list<const char*> dlls) {
    if(!imageModule) return nullptr;
    const unsigned char* base=reinterpret_cast<const unsigned char*>(imageModule);
    const auto* dos=reinterpret_cast<const IMAGE_DOS_HEADER*>(base);
    if(dos->e_magic!=IMAGE_DOS_SIGNATURE || dos->e_lfanew<=0) return nullptr;
    const auto* pe=reinterpret_cast<const IMAGE_NT_HEADERS*>(base+dos->e_lfanew);
    if(pe->Signature!=IMAGE_NT_SIGNATURE || pe->OptionalHeader.NumberOfRvaAndSizes<=IMAGE_DIRECTORY_ENTRY_IMPORT) return nullptr;
    const auto& imports=pe->OptionalHeader.DataDirectory[IMAGE_DIRECTORY_ENTRY_IMPORT];
    const std::size_t image=pe->OptionalHeader.SizeOfImage;
    if(!imports.VirtualAddress || imports.VirtualAddress>=image || imports.Size>image-imports.VirtualAddress) return nullptr;
    const auto* entries=reinterpret_cast<const IMAGE_IMPORT_DESCRIPTOR*>(base+imports.VirtualAddress);
    for(std::size_t i=0;i<imports.Size/sizeof(*entries) && entries[i].Name;++i) {
        const auto& entry=entries[i];
        if(entry.Name>=image || !entry.FirstThunk || entry.FirstThunk>=image ||
           sizeof(IMAGE_THUNK_DATA)>image-entry.FirstThunk) return nullptr;
        const char* raw=reinterpret_cast<const char*>(base+entry.Name);
        if(!std::memchr(raw,0,image-entry.Name)) return nullptr;
        const std::string name=lower_ascii(raw);
        if(std::find(dlls.begin(),dlls.end(),name)==dlls.end()) continue;
        const auto* thunk=reinterpret_cast<const IMAGE_THUNK_DATA*>(base+entry.FirstThunk);
        HMODULE dependency=nullptr;
        if(!thunk->u1.Function || !GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS,
           reinterpret_cast<LPCSTR>(thunk->u1.Function),&dependency)) return nullptr;
        if(GetProcAddress(dependency,symbol)) return dependency;
        FreeLibrary(dependency);
        return nullptr;
    }
    return nullptr;
}
#endif

struct Hip {
    using Address=void*;
#if defined(_WIN32)
    Library lib;
    Library driver{imported_runtime(lib.module(),"hipMalloc",{"amdhip64.dll","amdhip64_6.dll","amdhip64_7.dll"})};
#else
    Library lib;
    // dlsym on a DSO searches its linked dependencies. All HIP calls must
    // use the same runtime as the numerical library. Loading a separate highest-version
    // libamdhip64 can mix incompatible allocators and initializes LLVM even
    // on CPU-only machines lacking the math library.
    const Library& driver=lib;
#endif
    explicit Hip(std::initializer_list<const char*> names):lib(names) {}
    Count count=driver.get<Count>("hipGetDeviceCount"),version=driver.get<Count>("hipRuntimeGetVersion"),
          driverVersion=driver.get<Count>("hipDriverGetVersion"),current=driver.get<Count>("hipGetDevice");
    Attribute attr=driver.get<Attribute>("hipDeviceGetAttribute");
    Name name=driver.get<Name>("hipDeviceGetName"),pci=driver.get<Name>("hipDeviceGetPCIBusId");
    UUID uuid=driver.get<UUID>("hipDeviceGetUuid");
    Status (NF_GPU_CALL *set)(int)=driver.get<decltype(set)>("hipSetDevice");
    Mem memory=driver.get<Mem>("hipMemGetInfo");
    Status (NF_GPU_CALL *alloc)(void**,std::size_t)=driver.get<decltype(alloc)>("hipMalloc");
    Status (NF_GPU_CALL *free)(void*)=driver.get<decltype(free)>("hipFree");
    Status (NF_GPU_CALL *copy)(void*,const void*,std::size_t,int)=driver.get<decltype(copy)>("hipMemcpy");
    bool ready() const {
#ifndef _WIN32
        // A different globally exported HIP allocator can interpose imports
        // even when dlsym on the numerical library finds the intended linked dependency.
        auto global=reinterpret_cast<decltype(alloc)>(dlsym(RTLD_DEFAULT,"hipMalloc"));
        if(global && global!=alloc) return false;
#endif
        return count && version && driverVersion && current && attr && name && uuid && set &&
               memory && alloc && free && copy && lib;
    }
    Status upload(void* p,const void* host,std::size_t n){return copy(p,host,n,1);} // hipMemcpyHostToDevice
    Status download(void* host,void* p,std::size_t n){return copy(host,p,n,2);}
    struct Scope {
        Hip& a; int previous;
        Scope(Hip& api,int dev):a(api),previous(-1) {
            check(a.current(&previous),"get current HIP device");
            check(a.set(dev),"select HIP device");
        }
        ~Scope(){a.set(previous);}
    };
};

// Identity discovery uses only device properties. Intersect the resulting full
// identity set with the allocation policy BEFORE opening any per-device context.
struct Card { int index; Device d; };
inline std::vector<Card> cuda_cards(Cuda& api,const std::string& backend,const std::string& library) {
    std::vector<Card> rows;
    int count=api.deviceCount, driver=0;
    if(!api.ready() || library.empty() || count<1 || api.version(&driver)) return rows;
    for(int i=0;i<count;++i) {
        int dev=0,major=0,ccMinor=0,attr=0;
        if(api.get(&dev,i) || api.attr(&major,75,dev) || api.attr(&ccMinor,76,dev) || major<1) continue;
        UUID getter=api.uuid ? api.uuid : (major<8 ? api.oldUuid : nullptr);
        Uuid uuid{};
        char name[256]={},pci[40]={};
        if(!getter || getter(&uuid,dev) || !nonzero(uuid) || api.name(name,sizeof(name)-1,dev)) continue;
        Device d; d.backend=backend; d.vendor="NVIDIA"; d.platform="CUDA Driver"; d.name=name;
        d.driver=std::to_string(driver)+"|"+api.driver.identity("cuInit"); d.library=library; d.uuid=hex_bytes(uuid,true);
        d.id=backend+"-uuid-"+hex_bytes(uuid,false); d.idSource="device-uuid";
        if(major>=8 && api.oldUuid){
            // A physical GPU mask must not authorize a MIG instance. A future
            // MIG-specific allocation contract can explicitly name an instance.
            Uuid physical{}; if(api.oldUuid(&physical,dev) || std::memcmp(physical.bytes,uuid.bytes,16)) continue;
        } else if(major>=8 && allocation_restricted()) continue;
        if(api.pci && !api.pci(pci,sizeof(pci)-1,dev)) d.pciBusId=pci;
        d.computeCapability=std::to_string(major)+"."+std::to_string(ccMinor);
        d.architecture="sm_"+std::to_string(major)+std::to_string(ccMinor);
        d.fp64=major>1 || (major==1 && ccMinor>=3);
        if(!api.attr(&attr,16,dev)) d.computeUnits=attr; // CU_DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT
        if(!api.attr(&attr,18,dev)) d.memoryDomain=attr?"shared":"device";
        rows.push_back({dev,d});
    }
    // A process may have initialized a driver under a previous allocation.
    // Under a mask, every runtime-visible ordinal must have an admitted ID.
    if(allocation_restricted() && rows.size()!=static_cast<std::size_t>(count)) rows.clear();
    return rows;
}

inline std::vector<Card> hip_cards(Hip& api,const std::string& backend,const std::string& library) {
    std::vector<Card> rows;
    int count=0,rt=0,driver=0;
    if(!api.ready() || library.empty() || api.count(&count) || count<1 || count>256 || api.version(&rt) ||
       api.driverVersion(&driver)) return rows;
    for(int i=0;i<count;++i) {
        Uuid uuid{}; char name[256]={},pci[40]={}; int attr=0;
        if(api.uuid(&uuid,i) || !nonzero(uuid) || api.name(name,sizeof(name)-1,i)) continue;
        Device d; d.backend=backend; d.vendor="AMD"; d.platform="HIP"; d.name=name;
        d.driver="HIP "+std::to_string(rt)+"/"+std::to_string(driver)+"|"+api.driver.identity("hipMalloc");
        d.library=library;
        // AMD's ROCr HIP backend copies the 16 ASCII hex digits of the HSA
        // UUID (after GPU-) into hipUUID.bytes. Other HIP implementations
        // can use opaque binary UUIDs; never reinterpret those as ROCr IDs.
        bool asciiHex=std::all_of(uuid.bytes,uuid.bytes+16,[](unsigned char c){return std::isxdigit(c)!=0;});
        if(asciiHex){
            std::string amd(uuid.bytes,uuid.bytes+16);
            std::transform(amd.begin(),amd.end(),amd.begin(),[](unsigned char c){return char(std::tolower(c));});
            if(amd.find_first_not_of('0')==std::string::npos) continue;
            d.rocrUuid="GPU-"+amd; d.id=backend+"-uuid-"+amd; d.idSource="rocr-uuid";
        } else {
            d.uuid=hex_bytes(uuid,true); d.id=backend+"-uuid-"+hex_bytes(uuid,false); d.idSource="device-uuid";
        }
        if(api.pci && !api.pci(pci,sizeof(pci)-1,i)) d.pciBusId=pci;
        if(!api.attr(&attr,63,i)) d.computeUnits=attr; // hipDeviceAttributeMultiprocessorCount
        if(!api.attr(&attr,16,i)) d.memoryDomain=attr?"shared":"device"; // hipDeviceAttributeIntegrated
        // AMD's HIP device properties advertise arch.hasDoubles on its GPU
        // backend. Actual DP operation still requires successful calibration.
        d.fp64=true;
        rows.push_back({i,d});
    }
    // A process may have initialized a driver under a previous allocation.
    // Under a mask, every runtime-visible ordinal must have an admitted ID.
    if(allocation_restricted() && rows.size()!=static_cast<std::size_t>(count)) rows.clear();
    return rows;
}

inline bool authorized_set(const std::vector<Card>& rows) {
    std::set<std::string> ids;
    std::vector<Device> devices;
    for(const Card& c:rows){
        if(!ids.insert(c.d.id).second || !device_allowed(c.d)) return false;
        devices.push_back(c.d);
    }
    return devices_allowed(devices);
}
template<class Api>
std::vector<Device> observed(Api& api,const std::vector<Card>& rows) {
    std::vector<Device> result;
    if(!authorized_set(rows)) return result;
    for(const auto& c:rows) {
        Device d=c.d;
        try {
            typename Api::Scope selected(api,c.index);
            std::size_t available=0,total=0;
            if(!api.memory(&available,&total) && total && available<=total){
                d.totalBytes=static_cast<double>(total);
                d.freeBytes=static_cast<double>(available);
            }
        } catch(const std::exception&) {
            // Identity is observable even if the driver denies its context.
            // Unknown live headroom excludes an unqualified device at dispatch.
        }
        result.push_back(d);
    }
    return result;
}
inline int selected(const std::vector<Card>& rows,const std::string& id,Precision precision) {
    if(authorized_set(rows))
        for(const auto& c:rows)
            if(c.d.id==id && (precision!=Precision::dbl || c.d.fp64)) return c.index;
    throw std::runtime_error("Selected vendor device is unavailable or ambiguous");
}
} }
#endif
