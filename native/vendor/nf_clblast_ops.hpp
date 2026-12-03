// CLBlast's column-major TRSM and out-of-place transpose wrappers. Only the
// enclosing OpenCL translation unit includes this file.
template<class T> void solve(BlasApi& api,const Found& row,const Trsm& job,
                             BlasApi::Solve<T> call,ScratchSize query) {
    const std::size_t n=job.n,r=job.nrhs;
    if (!call || !query || !n || !r || n>INT_MAX/n || n>INT_MAX/r || !job.a || !job.b || !job.c)
        throw std::runtime_error("Invalid CLBlast TRSM dimensions, buffers or precision");
    const auto aBytes=n*n*sizeof(T), bBytes=n*r*sizeof(T);
    check_trsm_diagonal<T>(job);
    const std::size_t block=16; // CLBlast 1.6.3 Xtrsm::TrsmColMajor
    const std::size_t blocks=(n+block-1)/block;
    const auto inverseBytes=blocks*block*block*sizeof(T);
    const double base=double(aBytes)+2.0*bBytes+inverseBytes;
    std::size_t largest=std::max({aBytes,bBytes,inverseBytes});
    check_capacity(row.descriptor,base,largest,job.budgetBytes,"CLBlast TRSM operands and inverse blocks");
    Session& s=api.open(row.platform,row.card);
    Context ctx=s.context.object; Queue q=s.queue.object;
    // The library holds a duplicate RHS and padded inverse diagonal blocks.
    // Its diagonal and update GEMMs complete serially. Query each one with
    // the exact leading dimensions and offsets of this 1.6.3 implementation.
    // The peak includes the greatest of the reported temporaries.
    std::size_t peakTmp=0;
    auto measure=[&](std::size_t m,std::size_t k,std::size_t ao,std::size_t ld,
                     std::size_t bo,std::size_t co) {
        std::size_t bytes=0;
        checked(query(columnMajor,noTranspose,noTranspose,m,r,k,ao,ld,bo,n,co,n,&q,&bytes),
                "CLBlast TRSM GEMM workspace query");
        peakTmp=std::max(peakTmp,bytes);
    };
    for (std::size_t i=0;i<n;i+=block) {
        const auto w=std::min(block,n-i);
        measure(w,w,i*block,block,i,i);
        if (job.lower && i+w<n) measure(n-i-w,w,i+w+i*n,n,i,i+w);
        if (!job.lower && i) measure(i,w,i*n,n,i,0);
    }
    check_capacity(row.descriptor,base+peakTmp,std::max(peakTmp,largest),job.budgetBytes,"CLBlast TRSM workspace");
    I status=0;
    Lease<Buffer> a(api.buffer(ctx,memReadOnly|memCopyHost,aBytes,const_cast<void*>(job.a),&status),api.releaseBuffer);
    checked(status,"clCreateBuffer(TRSM matrix)");
    Lease<Buffer> b(api.buffer(ctx,memReadWrite|memCopyHost,bBytes,const_cast<void*>(job.b),&status),api.releaseBuffer);
    checked(status,"clCreateBuffer(TRSM RHS)");
    checked(call(columnMajor,141,job.lower?122:121,noTranspose,131,n,r,T(1),a.object,0,n,b.object,0,n,&q,nullptr),
            "CLBlastTrsm");
    checked(api.read(q,b.object,1,0,bBytes,job.c,0,nullptr,nullptr),"clEnqueueReadBuffer(TRSM)");
}

template<class T> void transpose(BlasApi& api,const Found& row,const Permutation& job,BlasApi::Copy<T> call) {
    if (!call || job.dims.size()!=2 || job.order!=std::vector<std::size_t>{1,0} ||
        !job.dims[0] || !job.dims[1] || job.dims[0]>INT_MAX/job.dims[1] || !job.input || !job.output)
        throw std::runtime_error("CLBlast supports a two-dimensional nonconjugating transpose");
    const auto m=job.dims[0],n=job.dims[1],count=m*n,bytes=count*sizeof(T);
    check_capacity(row.descriptor,2.0*bytes,bytes,job.budgetBytes,"CLBlast transpose buffers");
    const auto* input=static_cast<const T*>(job.input);
    // OMATCOPY multiplies by one. Arithmetic on a denormal, signed zero or
    // NaN can change bits across devices. Preserve those inputs on the host.
    for (std::size_t i=0;i<count;++i)
        if (!std::isnormal(input[i]) && !(input[i]==0 && !std::signbit(input[i])))
            throw std::runtime_error("CLBlast exact transpose requires normal values or positive zero");
    Session& s=api.open(row.platform,row.card);
    Queue q=s.queue.object; Context ctx=s.context.object;
    I status=0;
    Lease<Buffer> a(api.buffer(ctx,memReadOnly|memCopyHost,bytes,const_cast<void*>(job.input),&status),api.releaseBuffer);
    checked(status,"clCreateBuffer(transpose input)");
    Lease<Buffer> b(api.buffer(ctx,memReadWrite,bytes,nullptr,&status),api.releaseBuffer);
    checked(status,"clCreateBuffer(transpose output)");
    checked(call(columnMajor,112,m,n,T(1),a.object,0,m,b.object,0,n,&q,nullptr),"CLBlastOmatcopy");
    checked(api.read(q,b.object,1,0,bytes,job.output,0,nullptr,nullptr),"clEnqueueReadBuffer(transpose)");
}

template<class T> void complex_gemm(BlasApi& api,const Found& row,const ComplexGemm& job,
                                     Product<ClPair<T>> product,ScratchSize query) {
    const auto m=job.m,n=job.n,k=job.k;
    if (!product || !query || !job.ar || !job.br || !job.cr || !job.ci || !n || !m || !k ||
        m>INT_MAX/k || k>INT_MAX/n || m>INT_MAX/n)
        throw std::runtime_error("Invalid CLBlast complex GEMM dimensions or buffers");
    const auto largest=std::max({m*k,k*n,m*n})*sizeof(ClPair<T>);
    const double peak=(double(m*k)+double(k*n)+double(m*n))*sizeof(ClPair<T>);
    check_capacity(row.descriptor,peak,largest,job.budgetBytes,"CLBlast complex operands");
    auto pack=[](const void* re,const void* im,std::size_t count) {
        std::vector<ClPair<T>> packed(count);
        auto* r=static_cast<const T*>(re); auto* i=static_cast<const T*>(im);
        for (std::size_t j=0;j<count;++j) packed[j]=ClPair<T>(r[j],i?i[j]:T(0));
        return packed;
    };
    auto a=pack(job.ar,job.ai,m*k); auto b=pack(job.br,job.bi,k*n);
    std::vector<ClPair<T>> c(m*n);
    Gemm storage(job.precision,m,n,k,a.data(),b.data(),c.data(),job.budgetBytes);
    // The exact C/Z scratch query is evaluated before the device allocations.
    run(api,row,storage,product,query);
    auto* real=static_cast<T*>(job.cr); auto* imag=static_cast<T*>(job.ci);
    for (std::size_t j=0;j<c.size();++j) { real[j]=c[j].s[0]; imag[j]=c[j].s[1]; }
}
