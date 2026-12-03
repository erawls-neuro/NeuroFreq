// Batched, in-place complex transforms through cuFFT or AMD hipFFT/rocFFT.
// Input columns are independent length-N sequences. The gateway binds its
// storage precision; each call returns normalized inverse or unscaled forward
// coefficients, including for real input with an implicit zero imaginary part.
#include "nf_gpu_runtime.hpp"
#include "nf_complex_host.hpp"
#include <memory>

namespace nfvendor {
namespace {
using namespace gpu;

// hipFFT on AMD uses a pointer plan, unlike cuFFT's integer plan. Verify
// the AMD implementation's linked rocFFT image before calling its ABI.
template<class Plan> struct Functions {
    using Version=Status (NF_GPU_CALL *)(int*);
    using Create=Status (NF_GPU_CALL *)(Plan*);
    using Destroy=Status (NF_GPU_CALL *)(Plan);
    using Auto=Status (NF_GPU_CALL *)(Plan,int);
    using Make=Status (NF_GPU_CALL *)(Plan,int,int,int,std::size_t*);
    using Work=Status (NF_GPU_CALL *)(Plan,void*);
    template<class T> using Execute=Status (NF_GPU_CALL *)(Plan,Pair<T>*,Pair<T>*,int);
    Version version; Create create; Destroy destroy; Auto autoAllocation; Make make; Work work;
    Execute<float> single;
    Execute<double> dbl;

    Functions(const Library& lib,const std::string& prefix)
      :version(lib.get<Version>((prefix+"GetVersion").c_str())),
       create(lib.get<Create>((prefix+"Create").c_str())),
       destroy(lib.get<Destroy>((prefix+"Destroy").c_str())),
       autoAllocation(lib.get<Auto>((prefix+"SetAutoAllocation").c_str())),
       make(lib.get<Make>((prefix+"MakePlan1d").c_str())),
       work(lib.get<Work>((prefix+"SetWorkArea").c_str())),
       single(lib.get<Execute<float>>((prefix+"ExecC2C").c_str())),
       dbl(lib.get<Execute<double>>((prefix+"ExecZ2Z").c_str())) {}
    bool ready() const { return version && create && destroy && autoAllocation && make && work && single && dbl; }
};

struct CudaFft : Cuda {
    using Plan=int;
    Functions<Plan> fft{lib,"cufft"};
    CudaFft():Cuda({
#ifdef _WIN32
        "cufft64_12.dll","cufft64_11.dll","cufft64_10.dll"
#else
        "libcufft.so.12","libcufft.so.11","libcufft.so.10","libcufft.so.9.2","libcufft.so"
#endif
    }) {}
    std::vector<Card> cards() {
        int v=0;
        if(!ready() || !fft.ready() || fft.version(&v) || v<=0) return {};
        const auto file=lib.identity("cufftExecC2C");
        return file.empty()?std::vector<Card>{}:cuda_cards(*this,"cufft","cuFFT "+std::to_string(v)+"|"+file);
    }
};

struct HipFft : Hip {
    using Plan=void*;
#ifdef _WIN32
    Library roc{imported_runtime(lib.module(),"rocfft_execute",{"rocfft.dll"})};
#else
    const Library& roc=lib; // dlsym includes this exact hipFFT image's dependencies.
#endif
    Functions<Plan> fft{lib,"hipfft"};
    HipFft():Hip({
#ifdef _WIN32
        "hipfft.dll"
#else
        "libhipfft.so.1","libhipfft.so.0","libhipfft.so"
#endif
    }) {}
    std::vector<Card> cards() {
        using RocVersion=Status (NF_GPU_CALL *)(char*,std::size_t);
        const auto version=roc.get<RocVersion>("rocfft_get_version_string");
        int v=0; char underlying[128]={};
        if(!ready() || !fft.ready() || !version || fft.version(&v) || v<=0 ||
           version(underlying,sizeof(underlying)-1) || !*underlying) return {};
        const auto wrapper=lib.identity("hipfftExecC2C"), engine=roc.identity("rocfft_execute");
        if(wrapper.empty() || engine.empty()) return {};
        return hip_cards(*this,"rocfft","hipFFT "+std::to_string(v)+"|"+wrapper+
                         "|rocFFT "+underlying+"|"+engine);
    }
};

// An owned plan is destroyed during stack unwinding even if planning or
// computation fails. Keep its work area alive until after plan destruction.
template<class Api> struct OwnedPlan {
    Api& api;
    typename Api::Plan value{};
    explicit OwnedPlan(Api& a):api(a) { check(api.fft.create(&value),"create FFT plan"); }
    ~OwnedPlan(){api.fft.destroy(value);}
    OwnedPlan(const OwnedPlan&)=delete;
    OwnedPlan& operator=(const OwnedPlan&)=delete;
};

template<class Api,class T>
void transform(Api& api,int ordinal,const Fft& job,typename Functions<typename Api::Plan>::template Execute<T> exec) {
    if(!job.real || !job.outReal || !job.outImag) throw std::invalid_argument("Missing FFT host buffer");
    static_assert(sizeof(Pair<T>)==2*sizeof(T),"Incompatible interleaved complex representation");
    const std::size_t bytes=matrix_bytes(job.length,job.batch,sizeof(Pair<T>));
    typename Api::Scope scope(api,ordinal);
    std::size_t before=0,available=0,total=0;
    check(api.memory(&before,&total),"measure FFT device memory");
    if(!total || before>total || bytes>before || !(bytes<=job.budgetBytes))
        throw std::runtime_error("FFT payload exceeds available device memory");

    std::unique_ptr<Buffer<Api>> workspace;
    OwnedPlan<Api> plan(api);
    check(api.fft.autoAllocation(plan.value,0),"disable automatic FFT workspace");
    std::size_t workBytes=0;
    // CUFFT_C2C / HIPFFT_C2C = 0x29. CUFFT_Z2Z / HIPFFT_Z2Z = 0x69.
    check(api.fft.make(plan.value,static_cast<int>(job.length),sizeof(T)==4?0x29:0x69,
                       static_cast<int>(job.batch),&workBytes),"build contiguous batched FFT plan");
    check(api.memory(&available,&total),"measure post-plan FFT memory");
    const auto metadata=before>available?before-available:0;
    const long double payload=static_cast<long double>(bytes)+workBytes;
    if(!total || available>total || payload>available || !(metadata+payload<=job.budgetBytes))
        throw std::runtime_error("FFT operands, plan and requested workspace exceed live capacity");
    if(workBytes) {
        workspace.reset(new Buffer<Api>(api,workBytes));
        check(api.fft.work(plan.value,workspace->pointer()),"bind bounded FFT workspace");
    }
    Buffer<Api> data(api,bytes);
    std::vector<Pair<T>> packed(bytes/sizeof(Pair<T>));
    pack_planes(job.real,job.imag,packed.data(),packed.size());
    check(api.upload(data.value,packed.data(),bytes),"upload FFT input");
    auto* p=static_cast<Pair<T>*>(data.pointer());
    check(exec(plan.value,p,p,job.inverse?1:-1),"execute complex FFT");
    check(api.download(packed.data(),data.value,bytes),"synchronize and read FFT output");
    // Both vendors return an unscaled inverse. MATLAB/Octave's ifft scales
    // by N along the transformed dimension, independently for each batch.
    const T scale=job.inverse?T(1)/T(job.length):T(1);
    unpack_planes(packed.data(),job.outReal,job.outImag,packed.size(),scale);
}

template<class Api> std::vector<Device> fft_devices(const std::string& backend) {
    if(!provider_allowed(backend)) return {};
    Api api;
    return observed(api,api.cards());
}

template<class Api> void fft_on(const std::string& backend,const std::string& id,const Fft& job) {
    if(!provider_allowed(backend)) throw std::runtime_error("FFT device allocation is unavailable");
    Api api; const int idx=selected(api.cards(),id,job.precision);
    if(job.precision==Precision::single) transform<Api,float>(api,idx,job,api.fft.single);
    else if(job.precision==Precision::dbl) transform<Api,double>(api,idx,job,api.fft.dbl);
    else throw std::invalid_argument("Unsupported FFT precision");
}
}

std::vector<Device> cufft_devices(){return fft_devices<CudaFft>("cufft");}
std::vector<Device> rocfft_devices(){return fft_devices<HipFft>("rocfft");}
void cuda_fft(const std::string& id,const Fft& job){fft_on<CudaFft>("cufft",id,job);}
void hip_fft(const std::string& id,const Fft& job){fft_on<HipFft>("rocfft",id,job);}
}
