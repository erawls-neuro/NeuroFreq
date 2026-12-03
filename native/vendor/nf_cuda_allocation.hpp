// Independent Linux evidence for the common Slurm CUDA_VISIBLE_DEVICES=0[,1,...]
// convention. A CUDA runtime already loaded in MATLAB can have cached a previous
// mapping. Only admit UUIDs that also belong to the process's complete accessible
// set of physical NVIDIA data devices. This helper never opens a CUDA context.
#ifndef NF_CUDA_ALLOCATION_HPP
#define NF_CUDA_ALLOCATION_HPP
#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#ifdef __linux__
#include <dirent.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/sysmacros.h>
#include <unistd.h>
#endif

namespace nfvendor {
namespace allocation_detail {
// Slurm commonly renumbers the allocated devices consecutively inside a job.
// An arbitrary list or permutation needs a different independent mapping.
inline unsigned dense_count(const std::string& mask) {
    if (mask.empty() || mask.back()==',') return 0;
    unsigned count=0;
    std::istringstream ids(mask);
    std::string id;
    while (std::getline(ids,id,',')) {
        if (count==65536 || id!=std::to_string(count)) return 0;
        ++count;
    }
    return count;
}

inline std::string strip(const std::string& value) {
    const auto first=value.find_first_not_of(" \t\r");
    return first==std::string::npos ? "" : value.substr(first,value.find_last_not_of(" \t\r")-first+1);
}

inline std::string physical_uuid(const std::string& value) {
    if (value.size()!=40 || value.substr(0,4)!="GPU-") return {};
    std::string key;
    for (std::size_t i=4;i<value.size();++i) {
        const char c=value[i];
        if (i==12 || i==17 || i==22 || i==27) { if (c!='-') return {}; continue; }
        if (c>='0' && c<='9') key+=c;
        else if (c>='a' && c<='f') key+=c;
        else if (c>='A' && c<='F') key+=static_cast<char>(c-'A'+'a');
        else return {};
    }
    return key.find_first_not_of('0')==std::string::npos ? "" : key;
}

#ifdef __linux__
inline bool launch_masks_match() {
    // /proc/self/environ describes the process launch environment. Avoid relying
    // on a device runtime initialized before the interpreter changed a mask.
    std::ifstream input("/proc/self/environ",std::ios::binary);
    if (!input) return false;
    const char* keys[]={"SLURM_JOB_ID","SLURM_JOBID","SLURM_STEP_ID","SLURM_JOB_GPUS",
        "SLURM_STEP_GPUS","CUDA_VISIBLE_DEVICES","CUDA_DEVICE_ORDER","NVIDIA_VISIBLE_DEVICES"};
    std::set<std::string> seen;
    std::string pair;
    while (std::getline(input,pair,'\0')) {
        const auto eq=pair.find('=');
        if (eq==std::string::npos) continue;
        const auto key=pair.substr(0,eq);
        for (const char* name:keys) {
            if (key!=name) continue;
            const char* now=std::getenv(name);
            if (!now || pair.substr(eq+1)!=now || !seen.insert(key).second) return false;
        }
    }
    if (!input.eof()) return false;
    for (const char* name:keys) if (std::getenv(name) && !seen.count(name)) return false;
    const char* job=std::getenv("SLURM_JOB_ID");
    if (!job || !*job) job=std::getenv("SLURM_JOBID");
    return job && *job;
}

inline int nvidia_major() {
    std::ifstream nodes("/proc/devices");
    std::string line, name;
    while (std::getline(nodes,line)) {
        int n=-1;
        std::istringstream fields(line);
        if (fields>>n>>name && name=="nvidia-frontend") return n;
    }
    return -1;
}

inline bool read_card(std::istream& info,std::string& uuid,unsigned& devMinor) {
    std::string line,minorText;
    bool uuidSeen=false,minorSeen=false;
    while (std::getline(info,line)) {
        auto at=line.find(':');
        if (at==std::string::npos) continue;
        const auto field=strip(line.substr(0,at));
        if (field=="GPU UUID") {
            if (uuidSeen) return false;
            uuid=physical_uuid(strip(line.substr(at+1))); uuidSeen=true;
        }
        if (field=="Device Minor") {
            if (minorSeen) return false;
            minorText=strip(line.substr(at+1)); minorSeen=true;
        }
    }
    if (!info.eof() || !uuidSeen || !minorSeen || uuid.empty() || minorText.empty() || minorText.size()>5 ||
        minorText.find_first_not_of("0123456789")!=std::string::npos) return false;
    devMinor=static_cast<unsigned>(std::strtoul(minorText.c_str(),nullptr,10));
    return minorText==std::to_string(devMinor);
}
#endif
} // namespace allocation_detail

inline bool verified_cuda_ordinals(const char* mask,std::set<std::string>& hexKeys) {
    hexKeys.clear();
#ifdef __linux__
    using namespace allocation_detail;
    const unsigned count=dense_count(mask?mask:"");
    if (!count || !launch_masks_match()) return false;
    const int drvMajor=nvidia_major();
    if (drvMajor<0) return false;
    const std::string proc="/proc/driver/nvidia/gpus";
    DIR* directory=opendir(proc.c_str());
    if (!directory) return false;
    std::set<unsigned> minors;
    std::set<std::string> all,allowed;
    bool valid=true;
    while (valid) {
        errno=0;
        const auto* entry=readdir(directory);
        if (!entry) {valid=errno==0;break;}
        const std::string name=entry->d_name;
        if (name=="." || name=="..") continue;
        std::ifstream info(proc+"/"+name+"/information");
        std::string uuid; unsigned small=0;
        if (!info || !read_card(info,uuid,small) || !all.insert(uuid).second || !minors.insert(small).second) { valid=false;break; }
        const std::string device="/dev/nvidia"+std::to_string(small);
        int fd=open(device.c_str(),O_RDWR|O_CLOEXEC|O_NONBLOCK|O_NOFOLLOW);
        if (fd<0) {
            if (errno==EACCES || errno==EPERM || errno==ENOENT) continue;
            valid=false;break;
        }
        struct stat st{};
        valid=fstat(fd,&st)==0 && S_ISCHR(st.st_mode) &&
              major(st.st_rdev)==static_cast<unsigned>(drvMajor) && minor(st.st_rdev)==small;
        close(fd);
        if (valid) allowed.insert(uuid);
    }
    closedir(directory);
    if (!valid || allowed.size()!=count) return false;
    hexKeys.swap(allowed);return true;
#else
    (void)mask;return false;
#endif
}
}
#endif
