// A provider may inspect identity metadata before a job, but only an authorized
// physical device may receive a context, allocation or computation.
#ifndef NF_VISIBILITY_HPP
#define NF_VISIBILITY_HPP
#include "nf_vendor.hpp"
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <set>
#include <sstream>
#if defined(__linux__)
#include "nf_cuda_allocation.hpp"
#endif

namespace nfvendor {
inline std::string lower_ascii(std::string s) {
    for(char& c:s) c=static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}
// Require one complete, nonzero UUID. Accept the standard dashed GPU- form
// or a 32-digit driver UUID. ROCr reports its own 16-digit GPU identifier.
inline std::string allocation_uuid(std::string value,bool amd) {
    value=lower_ascii(value);
    if(value.compare(0,4,"gpu-")==0) value.erase(0,4);
    if(!amd && value.size()==36){
        for(unsigned n:{23U,18U,13U,8U}){
            if(value[n]!='-') return {};
            value.erase(n,1);
        }
    }
    if(value.size()!=(amd?16U:32U) || value.find_first_not_of("0123456789abcdef")!=std::string::npos ||
       value.find_first_not_of('0')==std::string::npos) return {};
    return value;
}
inline bool allocation_uuid_list(const char* value,bool amd,std::set<std::string>& ids) {
    ids.clear();
    if(!value || !*value || std::string(value).back()==',') return false;
    std::istringstream input(value);
    std::string token;
    while(std::getline(input,token,',')) {
        // The GPU- prefix distinguishes an identity mask from an ordinal.
        if(lower_ascii(token).compare(0,4,"gpu-")!=0) return false;
        std::string id=allocation_uuid(token,amd);
        if(id.empty() || !ids.insert(id).second) return false;
    }
    return !ids.empty();
}
struct Allocation {
    bool restricted=false;
    std::string backend;
    std::set<std::string> ids;
};
// Mesa accepts either a comma-separated list of Gallium drivers or device
// selectors such as "iris:1". Bare names enable whole drivers and may be
// necessary for Rusticl to expose any GPUs. Indexed/empty selectors change
// the visible set and cannot authorize a physical device across backends.
inline bool bare_rusticl_drivers(const char* value) {
    bool beginning=true;
    for(const char* p=value; *p; ++p) {
        bool letter=(*p>='a' && *p<='z') || (*p>='A' && *p<='Z');
        if(beginning && !letter) return false;
        if(!letter && *p!=',' && *p!='_' && (*p<'0' || *p>'9')) return false;
        beginning=(*p==',');
    }
    return !beginning;
}
inline Allocation allocation() {
    Allocation a;
    const char* rusticl=std::getenv("RUSTICL_ENABLE");
    if((rusticl && !bare_rusticl_drivers(rusticl)) || std::getenv("RUSTICL_DEVICE_TYPE")) {
        a.restricted=true; return a;
    }
    for(const char* key:{"PBS_JOBID","LSB_JOBID","JOB_ID","FLUX_JOB_ID","FLUX_URI","COBALT_JOBID",
            "OPENCL_VISIBLE_DEVICES","OCL_VISIBLE_DEVICES","ONEAPI_DEVICE_SELECTOR","ZE_AFFINITY_MASK",
            "HSA_VISIBLE_DEVICES","CUDA_DEVICE_ORDINAL","GPU_DEVICE_ORDINAL","SYCL_DEVICE_FILTER",
            "GPU_VISIBLE_DEVICES","GGML_VK_VISIBLE_DEVICES"})
        if(std::getenv(key)){a.restricted=true; return a;}
    bool slurm=false;
    for(const char* k:{"SLURM_JOB_ID","SLURM_JOBID","SLURM_STEP_ID","SLURM_STEPID","SLURM_JOB_GPUS","SLURM_STEP_GPUS"})
        if(std::getenv(k)) slurm=true;
    const char* cuda=std::getenv("CUDA_VISIBLE_DEVICES");
    const char* hip=std::getenv("HIP_VISIBLE_DEVICES");
    const char* rocr=std::getenv("ROCR_VISIBLE_DEVICES");
    const char* container=std::getenv("NVIDIA_VISIBLE_DEVICES");
    if(container && std::string(container)=="all") container=nullptr;
    a.restricted=slurm||cuda||hip||rocr||container;
    if(!a.restricted) return a;
    if(hip || rocr) {
        if(cuda||container||!allocation_uuid_list(rocr?rocr:hip,true,a.ids)) return a;
        if(hip && rocr) {
            std::set<std::string> second;
            if(!allocation_uuid_list(hip,true,second)||second!=a.ids) return a;
        }
        a.backend="rocblas"; return a;
    }
    if(!cuda && slurm) return a;
    if(!allocation_uuid_list(cuda?cuda:container,false,a.ids)) {
#if defined(__linux__)
        a.ids.clear();
        if(!slurm||!cuda||!verified_cuda_ordinals(cuda,a.ids)||a.ids.empty()) return a;
#else
        return a;
#endif
    }
    if(container){
        std::set<std::string> other;
        if(!allocation_uuid_list(container,false,other) ||
           !std::includes(other.begin(),other.end(),a.ids.begin(),a.ids.end())) return a;
    }
    a.backend="cublas"; return a;
}
inline bool allocation_restricted() { return allocation().restricted; }
// Allocation masks identify a vendor driver namespace, shared by its math libraries.
inline std::string allocation_backend(const std::string& provider) {
    if(provider=="cufft" || provider=="cusolver" || provider=="cutensor") return "cublas";
    if(provider=="rocfft" || provider=="rocsolver") return "rocblas";
    return provider;
}
inline bool provider_allowed(const std::string& backend) {
    auto a=allocation(); return !a.restricted || a.backend==allocation_backend(backend);
}
inline bool device_allowed(const Device& device) {
    auto a=allocation();
    if(!a.restricted) return true;
    if(a.backend!=allocation_backend(device.backend) || a.backend.empty()) return false;
    const bool amd=a.backend=="rocblas";
    return a.ids.count(allocation_uuid(amd?device.rocrUuid:device.uuid,amd))==1;
}
inline bool devices_allowed(const std::vector<Device>& rows) {
    auto a=allocation();
    if(!a.restricted) return true;
    std::set<std::string> actual;
    for(const auto& row:rows) {
        if(!device_allowed(row)) return false;
        const bool amd=a.backend=="rocblas";
        if(!actual.insert(allocation_uuid(amd?row.rocrUuid:row.uuid,amd)).second) return false;
    }
    return !a.backend.empty() && a.ids==actual;
}
}
#endif
