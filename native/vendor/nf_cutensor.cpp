// cuTENSOR v2 permutation. NF supplies packed column-major descriptors and
// zero workspace, with one upload and one blocking download. The identity
// operation multiplies by one. Only normal IEEE values and +0 enter this
// path; the interpreter copies all exceptional bit patterns on the host.
#include "nf_gpu_runtime.hpp"
#include <numeric>
namespace nfvendor {
namespace {
using namespace gpu;
using Desc=void*;
using Destroy=Status (*)(Desc);
struct Tensor : Cuda {
#ifdef _WIN32
    Tensor():Cuda({"cutensor.dll","cutensor64_2.dll"}) {}
#else
    Tensor():Cuda({"libcutensor.so.2"}) {}
#endif
    std::size_t (*version)()=lib.get<decltype(version)>("cutensorGetVersion");
    Status (*create)(Desc*)=lib.get<decltype(create)>("cutensorCreate");
    Status (*describe)(Desc,Desc*,std::uint32_t,const std::int64_t*,const std::int64_t*,int,std::uint32_t)
        =lib.get<decltype(describe)>("cutensorCreateTensorDescriptor");
    Status (*operation)(Desc,Desc*,Desc,const std::int32_t*,int,Desc,const std::int32_t*,Desc)
        =lib.get<decltype(operation)>("cutensorCreatePermutation");
    Status (*preference)(Desc,Desc*,int,int)=lib.get<decltype(preference)>("cutensorCreatePlanPreference");
    Status (*plan)(Desc,Desc*,Desc,Desc,std::uint64_t)=lib.get<decltype(plan)>("cutensorCreatePlan");
    Status (*run)(Desc,Desc,const void*,const void*,void*,void*)=lib.get<decltype(run)>("cutensorPermute");
    Destroy destroy=lib.get<Destroy>("cutensorDestroy");
    Destroy destroyTensor=lib.get<Destroy>("cutensorDestroyTensorDescriptor");
    Destroy destroyOp=lib.get<Destroy>("cutensorDestroyOperationDescriptor");
    Destroy destroyPref=lib.get<Destroy>("cutensorDestroyPlanPreference");
    Destroy destroyPlan=lib.get<Destroy>("cutensorDestroyPlan");
    // These exported constants are pointers to opaque compute descriptors.
    Desc const* fp32=lib.get<Desc const*>("CUTENSOR_COMPUTE_DESC_32F");
    Desc const* fp64=lib.get<Desc const*>("CUTENSOR_COMPUTE_DESC_64F");
    std::string fingerprint() const {
        if(!version || version()/10000!=2 || !create || !describe || !operation || !preference ||
           !plan || !run || !destroy || !destroyTensor || !destroyOp || !destroyPref || !destroyPlan ||
           !fp32 || !*fp32) return {};
        const auto image=lib.identity("cutensorPermute");
        return image.empty()?image:"cuTENSOR/"+std::to_string(version())+" "+image;
    }
};
struct Descriptor {
    Desc value=nullptr;
    Destroy release;
    explicit Descriptor(Destroy fn):release(fn) {}
    ~Descriptor(){if(value) release(value);}
    Descriptor(const Descriptor&)=delete;
    Descriptor& operator=(const Descriptor&)=delete;
};
std::vector<Card> cards(Tensor& api) {
    auto rows=cuda_cards(api,"cutensor",api.fingerprint());
    for(auto& row:rows) row.d.fp64=row.d.fp64 && api.fp64 && *api.fp64;
    return rows;
}
template<class T> bool copy_safe(const void* input,std::size_t count) {
    const auto* a=static_cast<const T*>(input);
    for(std::size_t i=0;i<count;++i)
        if(!std::isnormal(a[i]) && !(a[i]==0 && !std::signbit(a[i]))) return false;
    return true;
}
}

std::vector<Device> cutensor_devices() {
    if(!provider_allowed("cutensor")) return {};
    Tensor api; return observed(api,cards(api));
}
void cutensor_permute(const std::string& id,const Permutation& job) {
    using namespace gpu;
    if(!provider_allowed("cutensor")) throw std::runtime_error("cuTENSOR outside allocation");
    const std::size_t rank=job.dims.size();
    if(rank<2 || rank>32 || job.order.size()!=rank || !job.input || !job.output)
        throw std::runtime_error("Invalid cuTENSOR layout");
    const bool single=job.precision==Precision::single;
    const std::size_t width=single?sizeof(float):sizeof(double);
    std::vector<std::int64_t> in(rank),out(rank);
    std::vector<std::int32_t> mode(rank),order(rank);
    std::vector<bool> seen(rank,false);
    std::size_t bytes=width;
    for(std::size_t i=0;i<rank;++i) {
        const auto extent=job.dims[i],axis=job.order[i];
        if(!extent || extent>static_cast<std::uint64_t>(INT64_MAX) ||
           bytes>std::numeric_limits<std::size_t>::max()/extent || axis>=rank || seen[axis])
            throw std::runtime_error("Unrepresentable or repeated cuTENSOR axis");
        seen[axis]=true; bytes*=extent;
        in[i]=static_cast<std::int64_t>(extent);
        order[i]=static_cast<std::int32_t>(axis);
    }
    for(std::size_t i=0;i<rank;++i) out[i]=in[order[i]];
    std::iota(mode.begin(),mode.end(),0);
    if(!(2.0L*bytes<=job.budgetBytes) || !(single?copy_safe<float>(job.input,bytes/width):
                                                copy_safe<double>(job.input,bytes/width)))
        throw std::runtime_error("cuTENSOR budget or exact-copy input contract excludes this permutation");
    Tensor api;
    Cuda::Scope scope(api,selected(cards(api),id,job.precision));
    std::size_t initial=0,available=0,total=0;
    check(api.memory(&initial,&total),"CUDA initial memory");
    if(!total || initial>total || bytes>initial/2) throw std::runtime_error("Insufficient CUDA headroom");
    Descriptor handle(api.destroy),a(api.destroyTensor),b(api.destroyTensor),op(api.destroyOp),
               pref(api.destroyPref),plan(api.destroyPlan);
    check(api.create(&handle.value),"cuTENSOR create");
    const int dtype=single?0:1; // CUDA_R_32F or CUDA_R_64F
    // Null strides request a packed layout; CUDA allocations satisfy 128-byte alignment.
    check(api.describe(handle.value,&a.value,static_cast<std::uint32_t>(rank),in.data(),nullptr,dtype,128),"cuTENSOR input layout");
    check(api.describe(handle.value,&b.value,static_cast<std::uint32_t>(rank),out.data(),nullptr,dtype,128),"cuTENSOR output layout");
    check(api.operation(handle.value,&op.value,a.value,mode.data(),1,b.value,order.data(),
                        *(single?api.fp32:api.fp64)),"cuTENSOR identity permutation");
    check(api.preference(handle.value,&pref.value,-1,0),"cuTENSOR default non-JIT plan preference");
    check(api.plan(handle.value,&plan.value,op.value,pref.value,0),"cuTENSOR zero-workspace plan");
    check(api.memory(&available,&total),"CUDA post-plan memory");
    const std::size_t used=initial>available?initial-available:0;
    if(!total || available>total || bytes>available/2 || 2.0L*bytes+used>job.budgetBytes)
        throw std::runtime_error("cuTENSOR plan and buffers exceed the current budget");
    Buffer<Cuda> input(api,bytes),output(api,bytes);
    check(api.upload(input.value,job.input,bytes),"CUDA permutation upload");
    const float fone=1.0f; const double done=1.0;
    const void* alpha=single?static_cast<const void*>(&fone):static_cast<const void*>(&done);
    check(api.run(handle.value,plan.value,alpha,input.pointer(),output.pointer(),nullptr),"cuTENSOR permute");
    check(api.download(job.output,output.value,bytes),"CUDA permutation download");
}
}
