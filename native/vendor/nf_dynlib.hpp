// Dynamic vendor entry points. Missing SDKs never create an NF link-time dependency.
#ifndef NF_DYNLIB_HPP
#define NF_DYNLIB_HPP
#include <initializer_list>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>
#include <stdexcept>
#if defined(__linux__)
#include <fstream>
#include <cstdio>
#include <cstdint>
#include <sys/sysmacros.h>
#endif
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#include <cstdlib>
#include <sys/stat.h>
#endif

namespace nfvendor {
class Library {
public:
#ifdef _WIN32
    // Adopt one reference returned by GetModuleHandleEx. Used to resolve HIP
    // functions from the DLL already bound to rocBLAS's import table.
    explicit Library(HMODULE acquired): h_(acquired) {}
    HMODULE module() const { return h_; }
#endif
    explicit Library(std::initializer_list<const char*> names) {
        for (const char* name : names) {
#ifdef _WIN32
            // Never consult the current working directory for a vendor DLL.
            h_ = open_windows(name);
#else
            int flags=RTLD_LOCAL | RTLD_NOW;
#ifdef RTLD_NODELETE
            // HIP and several GPU drivers register LLVM process-global state.
            // Unloading/reloading their code can abort MATLAB/Octave on the
            // second probe. Release our reference while preserving the image.
            flags |= RTLD_NODELETE;
#endif
            h_ = dlopen(name,flags);
#endif
            if (h_) {
#ifdef _WIN32
                // Match RTLD_NODELETE semantics for runtimes whose global
                // registries outlive an individual MEX generation.
                HMODULE pinned=nullptr;
                GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_PIN,
                                   reinterpret_cast<LPCWSTR>(h_),&pinned);
#endif
                break;
            }
        }
    }
    ~Library() {
        if (!h_) return;
#ifdef _WIN32
        FreeLibrary(h_);
#else
        dlclose(h_);
#endif
    }
    Library(const Library&) = delete;
    Library& operator=(const Library&) = delete;
    explicit operator bool() const { return h_ != nullptr; }
    template<typename T> T get(const char* name) const {
        if (!h_) return nullptr;
#ifdef _WIN32
        // Win64 returns a generic function pointer. Copy its representation
        // into the declared vendor ABI type without an incompatible Fn cast.
        const FARPROC address=GetProcAddress(h_,name);
        static_assert(sizeof(T)==sizeof(address),"Unsupported Windows function pointer ABI");
        T typed=nullptr;
        if(address) std::memcpy(&typed,&address,sizeof(typed));
        return typed;
#else
        return reinterpret_cast<T>(dlsym(h_,name));
#endif
    }
    // Report the actual loaded image, including symlink resolution and filesystem
    // generation metadata for libraries that do not export their release number.
    std::string identity(const char* symbol) const {
        if (!get<void(*)()>(symbol)) return {};
        std::ostringstream os;
#ifdef _WIN32
        wchar_t path[32768];
        DWORD n=GetModuleFileNameW(h_,path,32768);
        if(!n || n>=32768) return {};
        WIN32_FILE_ATTRIBUTE_DATA info;
        if(!GetFileAttributesExW(path,GetFileExInfoStandard,&info)) return {};
        int chars=WideCharToMultiByte(CP_UTF8,0,path,int(n),nullptr,0,nullptr,nullptr);
        if(chars<=0) return {};
        std::string utf8(chars,'\0');
        WideCharToMultiByte(CP_UTF8,0,path,int(n),&utf8[0],chars,nullptr,nullptr);
        os<<utf8<<'|'<<info.nFileSizeHigh<<'.'<<info.nFileSizeLow<<'|'<<info.ftLastWriteTime.dwHighDateTime<<'.'<<info.ftLastWriteTime.dwLowDateTime;
#else
        Dl_info lib{};
        if(!dladdr(dlsym(h_,symbol),&lib) || !lib.dli_fname) return {};
        char* resolved=realpath(lib.dli_fname,nullptr);
        if(!resolved) throw std::runtime_error("Vendor module path disappeared; restart the interpreter after updating libraries.");
        std::string path(resolved); std::free(resolved);
        struct stat st;
        if(stat(path.c_str(),&st)) throw std::runtime_error("Loaded vendor module cannot be inspected.");
#if defined(__linux__)
        // A package manager can atomically replace an on-disk DSO while the
        // interpreter keeps the original code mapped. Do not write a ranking
        // for the old code under the new library identity.
        std::ifstream maps("/proc/self/maps");
        const auto address=reinterpret_cast<std::uintptr_t>(dlsym(h_,symbol));
        std::string line;
        while(std::getline(maps,line)) {
            unsigned long long start=0,end=0,inode=0;unsigned devMajor=0,devMinor=0;
            if(std::sscanf(line.c_str(),"%llx-%llx %*s %*s %x:%x %llu",&start,&end,&devMajor,&devMinor,&inode)!=5) continue;
            if(address<start || address>=end) continue;
            if(inode!=static_cast<unsigned long long>(st.st_ino) ||
               devMajor!=static_cast<unsigned>(major(st.st_dev)) ||
               devMinor!=static_cast<unsigned>(minor(st.st_dev)))
                throw std::runtime_error("Loaded vendor module was replaced on disk; restart the interpreter before calibrating.");
            break;
        }
#endif
        os<<path<<'|'<<st.st_dev<<'.'<<st.st_ino<<'|'<<st.st_size<<'|'<<st.st_mtime;
#if defined(__APPLE__)
        os<<'.'<<st.st_mtimespec.tv_nsec;
#elif defined(__linux__)
        os<<'.'<<st.st_mtim.tv_nsec;
#endif
#endif
        return os.str();
    }
private:
#ifdef _WIN32
    static HMODULE open_windows(const char* name) {
        std::string narrow(name);
        // All provider candidates use ASCII filenames. Configured paths may
        // contain arbitrary Unicode characters. Explicit configuration is
        // consulted only through absolute paths and keeps DLL dependencies
        // adjacent to the selected toolkit discoverable by Windows.
        std::wstring leaf(narrow.begin(),narrow.end());
        HMODULE h=LoadLibraryExW(leaf.c_str(),nullptr,LOAD_LIBRARY_SEARCH_DEFAULT_DIRS);
        if(h || leaf.find_first_of(L"/\\:")!=std::wstring::npos) return h;
        for(const wchar_t* key:{L"NF_VENDOR_LIB_DIR",L"CUDA_PATH",L"HIP_PATH",L"ROCM_PATH",L"CLBLAST_ROOT"}) {
            DWORD n=GetEnvironmentVariableW(key,nullptr,0);
            if(!n||n>32768) continue;
            std::vector<wchar_t> value(n);
            DWORD actual=GetEnvironmentVariableW(key,value.data(),n);
            if(!actual||actual>=n) continue;
            std::wstring base(value.data(),actual);
            bool drive=base.size()>=3 && base[1]==L':' && (base[2]==L'/' || base[2]==L'\\');
            bool unc=base.size()>=3 && base[0]==L'\\' && base[1]==L'\\';
            if(!drive && !unc) continue;
            bool explicitBin=std::wstring(key)==L"NF_VENDOR_LIB_DIR";
            const std::vector<std::wstring> tails=explicitBin?std::vector<std::wstring>{L"\\"}:
                std::vector<std::wstring>{L"\\bin\\",L"\\bin\\x64\\"};
            for(const auto& tail:tails) {
                std::wstring path=base+tail+leaf;
                h=LoadLibraryExW(path.c_str(),nullptr,LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR|LOAD_LIBRARY_SEARCH_DEFAULT_DIRS);
                if(h) return h;
            }
        }
        return nullptr;
    }
    HMODULE h_ = nullptr;
#else
    void* h_ = nullptr;
#endif
};
}
#endif
