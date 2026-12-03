// clFFT 2.x C ABI. This implementation shares OpenCL identity and queue handling
// with CLBlast and is included only by nf_clblast.cpp. A plan and all its array
// and scratch buffers are scoped to one synchronous host-to-host transform.
using Plan=std::size_t;
struct FftApi : Api {
#ifdef _WIN32
    Library fft{"clFFT.dll","libclFFT.dll"};
#elif defined(__APPLE__)
    Library fft{"libclFFT.2.dylib","libclFFT.dylib"};
#else
    Library fft{"libclFFT.so.2","libclFFT.so"};
#endif
    struct Setup { U major,minor,patch; alignas(8) UL debugFlags; };
    I(*version)(U*,U*,U*)=fft.get<decltype(version)>("clfftGetVersion");
    I(*setup)(const Setup*)=fft.get<decltype(setup)>("clfftSetup");
    I(*create)(Plan*,Context,int,const size_t*)=fft.get<decltype(create)>("clfftCreateDefaultPlan");
    I(*destroy)(Plan*)=fft.get<decltype(destroy)>("clfftDestroyPlan");
    I(*precision)(Plan,int)=fft.get<decltype(precision)>("clfftSetPlanPrecision");
    I(*batch)(Plan,size_t)=fft.get<decltype(batch)>("clfftSetPlanBatchSize");
    I(*distance)(Plan,size_t,size_t)=fft.get<decltype(distance)>("clfftSetPlanDistance");
    I(*layout)(Plan,int,int)=fft.get<decltype(layout)>("clfftSetLayout");
    I(*location)(Plan,int)=fft.get<decltype(location)>("clfftSetResultLocation");
    I(*scale)(Plan,int,float)=fft.get<decltype(scale)>("clfftSetPlanScale");
    using Callback=void(NF_CL_CALL*)(Plan,void*);
    I(*bake)(Plan,U,Queue*,Callback,void*)=fft.get<decltype(bake)>("clfftBakePlan");
    I(*temporary)(Plan,size_t*)=fft.get<decltype(temporary)>("clfftGetTmpBufSize");
    I(*transform)(Plan,int,U,Queue*,U,const Event*,Event*,Buffer*,Buffer*,Buffer)=
        fft.get<decltype(transform)>("clfftEnqueueTransform");
    bool initialized=false, noMemPlan=false;
    bool no_mem_plan() const {
        // clFFT samples this switch at setup. Its value can select another
        // algorithm for the same length and must be part of a timing key.
        return initialized?noMemPlan:std::getenv("CLFFT_REQUEST_LIB_NOMEMALLOC")!=nullptr;
    }
    bool supported() const {
        return ready() && same_loader(fft) && version && setup && create && destroy && precision &&
               batch && distance && layout && location && scale && bake && temporary && transform;
    }
    void initialize() {
        if (initialized) return;
        Setup data={};
        checked(version(&data.major,&data.minor,&data.patch),"clfftGetVersion");
        if (data.major!=2) throw std::runtime_error("Unsupported clFFT ABI");
        noMemPlan=no_mem_plan();
        checked(setup(&data),"clfftSetup");
        initialized=true;
    }
    // clfftTeardown destroys every plan in the process, including those owned
    // by other MEX libraries. Destroy only NF's plans. clFFT retains its
    // compiled-program cache for reuse by this process.
};
FftApi& fft_runtime() { static FftApi api; return api; }
std::vector<Found> enumerate(FftApi& api) {
    if (!api.supported()) return {};
    U major=0,minor=0,patch=0;
    if (api.version(&major,&minor,&patch) || major!=2) return {};
    const auto image=api.fft.identity("clfftEnqueueTransform");
    if (image.empty()) return {};
    return enumerate(api,"clfft",image+
        (api.no_mem_plan()?"; in-place plan requested":"; default plan"),true);
}

void check_fft_bytes(const Device& d,std::size_t plane,std::size_t work,double budget) {
    // clFFT bakes small constant-parameter buffers into its plan and can
    // allocate one intermediate workspace. The latter is explicitly sized
    // and provided by NF. Reserve an additional MiB for the plan constants.
    const double peak=2.0*plane+static_cast<double>(work)+(1u<<20);
    check_capacity(d,peak,std::max(plane,work),budget,"clFFT planes and plan workspace");
}
template<class T> void run_fft(FftApi& api,const Found& item,const Fft& job) {
    // One in-place transform along each contiguous column; API and kernel
    // index limits apply to the entire batch. Unsupported lengths decline.
    if (!job.real || !job.outReal || !job.outImag || !job.length || !job.batch ||
        job.length>INT_MAX/job.batch || job.length*job.batch>SIZE_MAX/sizeof(T))
        throw std::runtime_error("Invalid clFFT dimensions or host buffers");
    const std::size_t count=job.length*job.batch, plane=count*sizeof(T);
    check_fft_bytes(item.descriptor,plane,0,job.budgetBytes);
    api.initialize();
    Session& s=api.open(item.platform,item.card);
    Queue q=s.queue.object; Context ctx=s.context.object;
    struct PlanOwner {
        FftApi& api; Plan value=0;
        explicit PlanOwner(FftApi& api_) : api(api_) {}
        ~PlanOwner() { if (value) api.destroy(&value); }
    } plan(api);
    checked(api.create(&plan.value,ctx,1,&job.length),"clfftCreateDefaultPlan");
    checked(api.precision(plan.value,sizeof(T)==4?1:2),"clfftSetPlanPrecision");
    checked(api.layout(plan.value,2,2),"clfftSetLayout(planar)");
    checked(api.location(plan.value,1),"clfftSetResultLocation(in-place)");
    checked(api.batch(plan.value,job.batch),"clfftSetPlanBatchSize");
    checked(api.distance(plan.value,job.length,job.length),"clfftSetPlanDistance");
    const int direction=job.inverse?1:-1;
    // The scaling parameter in clFFT is *float*, even for an FP64 plan.
    // Normalize the completed inverse in storage precision on the host. This
    // avoids imposing an FP32 1/N error on non-power-of-two FP64 transforms.
    checked(api.scale(plan.value,direction,1.0f),"clfftSetPlanScale");
    checked(api.bake(plan.value,1,&q,nullptr,nullptr),"clfftBakePlan");
    std::size_t scratchBytes=0;
    checked(api.temporary(plan.value,&scratchBytes),"clfftGetTmpBufSize");
    check_fft_bytes(item.descriptor,plane,scratchBytes,job.budgetBytes);
    I status=0;
    auto* outImag=static_cast<T*>(job.outImag);
    const void* imaginary=job.imag;
    if (!imaginary) { std::fill(outImag,outImag+count,T(0)); imaginary=outImag; }
    Lease<Buffer> re(api.buffer(ctx,memReadWrite|memCopyHost,plane,const_cast<void*>(job.real),&status),api.releaseBuffer);
    checked(status,"clCreateBuffer(FFT real)");
    Lease<Buffer> im(api.buffer(ctx,memReadWrite|memCopyHost,plane,const_cast<void*>(imaginary),&status),api.releaseBuffer);
    checked(status,"clCreateBuffer(FFT imaginary)");
    Lease<Buffer> scratch(scratchBytes?api.buffer(ctx,memReadWrite,scratchBytes,nullptr,&status):nullptr,api.releaseBuffer);
    checked(status,"clCreateBuffer(FFT temporary)");
    Buffer data[]={re.object,im.object};
    checked(api.transform(plan.value,direction,1,&q,0,nullptr,nullptr,data,nullptr,scratch.object),"clfftEnqueueTransform");
    checked(api.read(q,re.object,1,0,plane,job.outReal,0,nullptr,nullptr),"clEnqueueReadBuffer(FFT real)");
    checked(api.read(q,im.object,1,0,plane,job.outImag,0,nullptr,nullptr),"clEnqueueReadBuffer(FFT imaginary)");
    if (job.inverse) {
        auto* outReal=static_cast<T*>(job.outReal);
        for (std::size_t i=0;i<count;++i) {
            outReal[i]/=static_cast<T>(job.length); outImag[i]/=static_cast<T>(job.length);
        }
    }
}
