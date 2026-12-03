// Single classic MEX entry point shared by MATLAB and GNU Octave. Vendor
// libraries are optional at runtime. MATLAB types never enter the math adapters.
#include "mex.h"
#include "nf_vendor.hpp"
#include "nf_visibility.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <set>
#include <memory>
#include <vector>
#include <stdexcept>
#include <utility>

namespace {
using namespace nfvendor;
struct Provider {
    const char* name;
    std::vector<Device> (*probe)();
    decltype(&cuda_gemm) gemm;
    decltype(&cuda_fft) fft;
    decltype(&cuda_chol) chol;
    decltype(&cuda_trsm) trsm;
    decltype(&cutensor_permute) permute;
    decltype(&cuda_svdvals) svdvals;
    decltype(&cuda_cgemm) cgemm;
};
const Provider providers[]={
    {"cublas",cuda_devices,cuda_gemm,nullptr,nullptr,cuda_trsm,nullptr,nullptr,cuda_cgemm},
    {"rocblas",hip_devices,hip_gemm,nullptr,nullptr,hip_trsm,nullptr,nullptr,hip_cgemm},
    {"clblast",cl_devices,cl_gemm,nullptr,nullptr,cl_trsm,cl_permute,nullptr,cl_cgemm},
    {"cufft",cufft_devices,nullptr,cuda_fft,nullptr,nullptr,nullptr,nullptr,nullptr},
    {"rocfft",rocfft_devices,nullptr,hip_fft,nullptr,nullptr,nullptr,nullptr,nullptr},
    {"clfft",clfft_devices,nullptr,cl_fft,nullptr,nullptr,nullptr,nullptr,nullptr},
    {"cusolver",cusolver_devices,nullptr,nullptr,cuda_chol,nullptr,nullptr,cuda_svdvals,nullptr},
    {"rocsolver",rocsolver_devices,nullptr,nullptr,hip_chol,nullptr,nullptr,hip_svdvals,nullptr},
    {"cutensor",cutensor_devices,nullptr,nullptr,nullptr,nullptr,cutensor_permute,nullptr,nullptr},
#ifdef __APPLE__
    {"mps",mps_devices,mps_gemm,nullptr,mps_chol,mps_trsm,nullptr,nullptr,nullptr},
#endif
};

std::vector<const char*> operations(const Provider& p,const Device& d) {
    std::vector<const char*> names;
    if(p.gemm) names.push_back("gemm");
    if(p.cgemm && d.cgemm) names.push_back("cgemm");
    if(p.fft) { names.push_back("fft"); names.push_back("ifft"); }
    if(p.chol && d.chol) names.push_back("chol");
    if(p.svdvals && d.svdvals) names.push_back("svdvals");
    if(p.trsm && d.trsm) names.push_back("trsm");
    if(p.permute && (d.backend=="cutensor" || d.transpose2D)) names.push_back("permute");
    return names;
}
std::string text(const mxArray* x) {
    if(!mxIsChar(x)||mxGetM(x)!=1||mxGetN(x)>1024)
        throw std::invalid_argument("Expected a character row no longer than 1024 characters.");
    char* raw=mxArrayToString(x);
    if(!raw) throw std::invalid_argument("Could not decode text argument.");
    std::string value(raw); mxFree(raw); return value;
}
std::vector<Device> inventory(const Provider& p) {
    if(!provider_allowed(p.name)) return {};
    auto rows=p.probe();
    // Reject ambiguous identities and providers that cannot attest their
    // library. Preserve separate backend rows for one physical adapter.
    std::set<std::string> ids,duplicates;
    for(const auto& d:rows) if(!ids.insert(d.id).second) duplicates.insert(d.id);
    rows.erase(std::remove_if(rows.begin(),rows.end(),[&](const Device& d){
        return d.id.empty() || duplicates.count(d.id) || d.backend!=p.name ||
               d.library.empty() || !device_allowed(d);
    }),rows.end());
    if(!devices_allowed(rows)) return {};
    return rows;
}
mxArray* describe(const std::vector<Device>& devices) {
    const char* fields[]={"id","name","vendor","architecture","backend","platform","driver","library",
        "uuid","rocrUuid","pciBusId","computeCapability","idSource","memoryDomain","totalBytes","freeBytes",
        "maxAllocationBytes","recommendedAvailableBytes","computeUnits","fp64","fp64Known","executionOps","usable"};
    mxArray* out=mxCreateStructMatrix(1,devices.size(),sizeof(fields)/sizeof(fields[0]),fields);
    for(std::size_t i=0;i<devices.size();++i) {
        const Device& d=devices[i];
        auto str=[&](const char* k,const std::string& v){mxSetField(out,i,k,mxCreateString(v.c_str()));};
        auto num=[&](const char* k,double v){mxSetField(out,i,k,mxCreateDoubleScalar(v));};
        str("id",d.id);str("name",d.name);str("vendor",d.vendor);str("architecture",d.architecture);
        str("backend",d.backend);str("platform",d.platform);str("driver",d.driver);str("library",d.library);
        str("uuid",d.uuid);str("rocrUuid",d.rocrUuid);str("pciBusId",d.pciBusId);
        str("computeCapability",d.computeCapability);str("idSource",d.idSource);str("memoryDomain",d.memoryDomain);
        num("totalBytes",d.totalBytes);num("freeBytes",d.freeBytes);num("maxAllocationBytes",d.maxAllocationBytes);
        num("recommendedAvailableBytes",d.recommendedAvailableBytes);num("computeUnits",d.computeUnits);
        mxSetField(out,i,"fp64",mxCreateLogicalScalar(d.fp64));mxSetField(out,i,"fp64Known",mxCreateLogicalScalar(d.fp64Known));
        std::vector<const char*> names;
        for(const auto& p:providers) if(d.backend==p.name) { names=operations(p,d); break; }
        mxArray* ops=mxCreateCellMatrix(1,names.size());
        for(std::size_t j=0;j<names.size();++j) mxSetCell(ops,j,mxCreateString(names[j]));
        mxSetField(out,i,"executionOps",ops);
        mxSetField(out,i,"usable",mxCreateLogicalScalar(true));
    }
    return out;
}
// Typed pointers are required by MATLAB's interleaved (-R2018a) ABI.
// Octave's ordinary mkoctfile --mex build exposes separate complex planes.
void* real_data(const mxArray* x) {
#if MX_HAS_INTERLEAVED_COMPLEX
    if(mxGetClassID(x)==mxSINGLE_CLASS) return mxGetSingles(x);
    return mxGetDoubles(x);
#else
    return mxGetData(x);
#endif
}

#if MX_HAS_INTERLEAVED_COMPLEX
template<class T> struct ComplexApi;
template<> struct ComplexApi<float> {
    static mxComplexSingle* data(const mxArray* x) {
#ifdef HAVE_OCTAVE
        // Octave 9/11's interleaved mxGetComplexSingles rejects a complex
        // single octave_value input. It exposes the same packed storage through
        // mxGetData; the production Octave builder normally uses separate planes.
        return static_cast<mxComplexSingle*>(mxGetData(x));
#else
        return mxGetComplexSingles(x);
#endif
    }
};
template<> struct ComplexApi<double> {
    static mxComplexDouble* data(const mxArray* x) { return mxGetComplexDoubles(x); }
};
#endif

// Separate-complex interpreters expose planes directly. Interleaved inputs
// require two temporary planes only for a complex operand. Results are copied
// into the interpreter's interleaved layout only after the operation returns.
template<class T> struct InputPlanes {
    const void *real=nullptr,*imag=nullptr;
#if MX_HAS_INTERLEAVED_COMPLEX
    std::vector<T> re,im;
#endif
    explicit InputPlanes(const mxArray* x) {
        if(!mxIsComplex(x)) {real=real_data(x);return;}
#if MX_HAS_INTERLEAVED_COMPLEX
        const std::size_t count=mxGetNumberOfElements(x);
        const auto* src=ComplexApi<T>::data(x);
        re.resize(count); im.resize(count);
        for(std::size_t i=0;i<count;++i){re[i]=src[i].real; im[i]=src[i].imag;}
        real=re.data(); imag=im.data();
#else
        real=mxGetData(x); imag=mxGetImagData(x);
#endif
    }
};
template<class T> struct OutputPlanes {
    void *real,*imag;
#if MX_HAS_INTERLEAVED_COMPLEX
    std::vector<T> re,im;
    mxArray* array;
#endif
    explicit OutputPlanes(mxArray* x) {
#if MX_HAS_INTERLEAVED_COMPLEX
        array=x;
        const std::size_t count=mxGetNumberOfElements(x);
        re.resize(count); im.resize(count); real=re.data(); imag=im.data();
#else
        real=mxGetData(x); imag=mxGetImagData(x);
#endif
    }
    void publish() {
#if MX_HAS_INTERLEAVED_COMPLEX
        auto* dst=ComplexApi<T>::data(array);
        for(std::size_t i=0;i<re.size();++i){dst[i].real=re[i]; dst[i].imag=im[i];}
#endif
    }
};

template<class T> void complex_operation(const Provider& p,const std::string& id,const mxArray* a,
                                        const mxArray* b,mxArray* c,Precision precision,bool inverse,double budget) {
    const std::size_t m=mxGetM(a),k=mxGetN(a);
    InputPlanes<T> left(a); OutputPlanes<T> out(c);
    if(b) {
        InputPlanes<T> right(b);
        p.cgemm(id,ComplexGemm{precision,m,static_cast<std::size_t>(mxGetN(b)),k,
                              left.real,left.imag,right.real,right.imag,out.real,out.imag,budget});
    } else {
        p.fft(id,Fft{precision,m,k,inverse,left.real,left.imag,out.real,out.imag,budget});
    }
    out.publish();
}

struct Shape {
    std::vector<mwSize> output;
    std::vector<std::size_t> inputDims,order;
    double peak=0,largest=0;
    bool lower=false;
};
void dense(const mxArray* x,mxClassID cls,bool matrix,bool complexAllowed) {
    if((cls!=mxDOUBLE_CLASS && cls!=mxSINGLE_CLASS) || mxGetClassID(x)!=cls ||
       mxIsEmpty(x) || mxIsSparse(x) || (!complexAllowed && mxIsComplex(x)) ||
       (matrix && mxGetNumberOfDimensions(x)!=2))
        throw std::invalid_argument("Expected nonempty dense arrays of matching precision and supported shape.");
}

// Normalize the accepted matrix order to double once per entry. An order
// vector has at most 32 entries. MATLAB integers up to 32 convert exactly.
std::size_t axis(const mxArray* x,std::size_t i,std::size_t rank) {
    double v=0;
    switch(mxGetClassID(x)) {
#if MX_HAS_INTERLEAVED_COMPLEX
#define NF_READ_AXIS(kind,type,getter) case kind: v=static_cast<double>(getter(x)[i]); break
#else
#define NF_READ_AXIS(kind,type,getter) case kind: v=static_cast<double>(static_cast<const type*>(mxGetData(x))[i]); break
#endif
        NF_READ_AXIS(mxSINGLE_CLASS,float,mxGetSingles);
        NF_READ_AXIS(mxDOUBLE_CLASS,double,mxGetDoubles);
        NF_READ_AXIS(mxINT8_CLASS,int8_T,mxGetInt8s);
        NF_READ_AXIS(mxUINT8_CLASS,uint8_T,mxGetUint8s);
        NF_READ_AXIS(mxINT16_CLASS,int16_T,mxGetInt16s);
        NF_READ_AXIS(mxUINT16_CLASS,uint16_T,mxGetUint16s);
        NF_READ_AXIS(mxINT32_CLASS,int32_T,mxGetInt32s);
        NF_READ_AXIS(mxUINT32_CLASS,uint32_T,mxGetUint32s);
        NF_READ_AXIS(mxINT64_CLASS,int64_T,mxGetInt64s);
        NF_READ_AXIS(mxUINT64_CLASS,uint64_T,mxGetUint64s);
#undef NF_READ_AXIS
        default: throw std::invalid_argument("Permutation order must be numeric.");
    }
    if(!(v>=1 && v<=rank && std::floor(v)==v)) throw std::invalid_argument("Invalid permutation axis.");
    return static_cast<std::size_t>(v)-1;
}

Shape shape(const std::string& op,const mxArray* a,const mxArray* const* extra) {
    const auto cls=mxGetClassID(a);
    const std::size_t width=cls==mxSINGLE_CLASS?sizeof(float):sizeof(double);
    bool fourier=op=="fft" || op=="ifft";
    dense(a,cls,op!="permute",fourier || op=="cgemm");
    const auto m=mxGetM(a), k=mxGetN(a);
    const double bytes=static_cast<double>(mxGetNumberOfElements(a))*width;
    Shape s;
    if(op=="permute") {
        const mxArray* indices=extra[0];
        const std::size_t rank=mxGetNumberOfElements(indices), nd=mxGetNumberOfDimensions(a);
        if(rank<nd || rank>32 || rank<2 || mxGetNumberOfDimensions(indices)!=2 ||
           (mxGetM(indices)!=1 && mxGetN(indices)!=1) || mxIsComplex(indices) || mxIsSparse(indices))
            throw std::invalid_argument("Permutation requires a real axis vector covering all dimensions, rank 2 to 32.");
        const auto* dims=mxGetDimensions(a);
        s.inputDims.assign(dims,dims+nd); s.inputDims.resize(rank,1);
        std::vector<bool> seen(rank,false);
        for(std::size_t i=0;i<rank;++i) {
            auto j=axis(indices,i,rank);
            if(seen[j]) throw std::invalid_argument("Repeated permutation axis.");
            seen[j]=true; s.order.push_back(j); s.output.push_back(static_cast<mwSize>(s.inputDims[j]));
        }
        s.peak=2*bytes; s.largest=bytes;
    } else if(fourier) {
        if(mxGetNumberOfElements(a)>std::numeric_limits<std::size_t>::max()/width/2)
            throw std::overflow_error("Complex FFT buffer exceeds the host address space.");
        s.output={static_cast<mwSize>(m),static_cast<mwSize>(k)};
        s.peak=2*bytes; s.largest=2*bytes; // minimum for in-place complex-to-complex
    } else if(op=="svdvals") {
        if(m<k) throw std::invalid_argument("Singular-value adapter expects a tall or square matrix.");
        s.output={static_cast<mwSize>(k),1};
        s.peak=bytes+static_cast<double>(k)*width; s.largest=bytes;
    } else {
        if(op!="gemm" && op!="cgemm") {
            const auto triangle=text(extra[op=="chol"?0:1]);
            if(m!=k || (triangle!="upper" && triangle!="lower"))
                throw std::invalid_argument("Specify a square coefficient matrix and upper or lower triangle.");
            s.lower=triangle=="lower";
        }
        if(op=="chol") {
            s.output={static_cast<mwSize>(m),static_cast<mwSize>(m)};
            s.peak=bytes; s.largest=bytes;
        } else {
            const mxArray* b=extra[0];
            const bool complexProduct=op=="cgemm";
            dense(b,cls,true,complexProduct);
            if(complexProduct && !mxIsComplex(a) && !mxIsComplex(b))
                throw std::invalid_argument("Use GEMM for two real operands.");
            if(mxGetM(b)!=k) throw std::invalid_argument("Inner matrix dimensions must agree.");
            const std::size_t n=mxGetN(b);
            const std::size_t element=complexProduct?2*width:width;
            if(static_cast<std::size_t>(m)>std::numeric_limits<std::size_t>::max()/element/n)
                throw std::overflow_error("Output matrix exceeds the host address space.");
            s.output={static_cast<mwSize>(m),static_cast<mwSize>(n)};
            double bbytes=static_cast<double>(mxGetNumberOfElements(b))*width;
            double cbytes=static_cast<double>(m)*n*width;
            const double planes=complexProduct?2:1;
            s.peak=planes*(bytes+bbytes+(op=="trsm"?0:cbytes)); // TRSM can overwrite device B
            s.largest=planes*std::max({bytes,bbytes,cbytes});
        }
    }
    return s;
}

double budget_argument(const mxArray* x) {
    if(!mxIsDouble(x)||mxIsComplex(x)||mxIsSparse(x)||mxGetNumberOfElements(x)!=1)
        throw std::invalid_argument("budgetBytes must be a scalar double.");
    const double value=mxGetScalar(x);
    if(!std::isfinite(value)||value<=0) throw std::invalid_argument("budgetBytes must be finite and positive.");
    return value;
}

void run(int nlhs,mxArray* plhs[],int nrhs,const mxArray* prhs[]) {
    if(nrhs<1||nlhs<1) throw std::invalid_argument("Request an output and specify a vendor operation.");
    const std::string op=text(prhs[0]);
    if(op=="abi" && nrhs==1 && nlhs==1){plhs[0]=mxCreateString("nf-vendor-math-v2");return;}
    if(op=="probe" && nrhs==1 && nlhs<=2){
        std::vector<Device> devices;
        std::vector<std::string> notes;
        for(const auto& p:providers) {
            try {
                auto rows=inventory(p); devices.insert(devices.end(),rows.begin(),rows.end());
            } catch(const std::exception& e){notes.emplace_back(std::string(p.name)+": "+e.what());}
        }
        plhs[0]=describe(devices);
        if(nlhs==2){plhs[1]=mxCreateCellMatrix(1,notes.size());
            for(std::size_t i=0;i<notes.size();++i) mxSetCell(plhs[1],i,mxCreateString(notes[i].c_str()));}
        return;
    }
    int required=0;
    const bool fourier=op=="fft" || op=="ifft";
    if(fourier || op=="svdvals") required=3;
    else if(op=="gemm" || op=="cgemm" || op=="chol" || op=="permute") required=4;
    else if(op=="trsm") required=5;
    if(!required || nlhs!=1 || (nrhs!=required && nrhs!=required+1))
        throw std::invalid_argument("Expected a supported operation, provider ID, operands and optional budget.");
    const std::string id=text(prhs[1]);
    const mxArray* a=prhs[2];
    const auto cls=mxGetClassID(a);
    const Precision precision=cls==mxSINGLE_CLASS?Precision::single:Precision::dbl;
    const Shape s=shape(op,a,prhs+3);
    double budget=nrhs==required+1?budget_argument(prhs[required]):std::numeric_limits<double>::infinity();
    for(const auto& p:providers) {
        if(id.compare(0,std::string(p.name).size()+1,std::string(p.name)+"-")!=0) continue;
        for(const auto& d:inventory(p)) if(d.id==id) {
            const auto ops=operations(p,d);
            if(std::find(ops.begin(),ops.end(),op)==ops.end())
                throw std::invalid_argument("Requested operation is unavailable on this provider.");
            if(cls==mxDOUBLE_CLASS && op!="permute" && (!d.fp64Known||!d.fp64))
                throw std::invalid_argument("Device cannot perform qualified FP64 arithmetic.");
            for(double ceiling : {d.freeBytes,d.recommendedAvailableBytes,d.totalBytes})
                if(std::isfinite(ceiling)) budget=std::min(budget,ceiling);
            if(s.peak>budget || (std::isfinite(d.maxAllocationBytes)&&s.largest>d.maxAllocationBytes))
                throw std::runtime_error("Array storage exceeds the device allocation budget.");
            if(!device_allowed(d)) throw std::runtime_error("Process allocation changed before execution.");
            using Output=std::unique_ptr<mxArray,decltype(&mxDestroyArray)>;
            const bool complexResult=fourier || op=="cgemm";
            Output c(mxCreateNumericArray(s.output.size(),s.output.data(),cls,complexResult?mxCOMPLEX:mxREAL),mxDestroyArray);
            if(complexResult) {
                const auto* b=fourier?nullptr:prhs[3];
                if(precision==Precision::single) complex_operation<float>(p,id,a,b,c.get(),precision,op=="ifft",budget);
                else complex_operation<double>(p,id,a,b,c.get(),precision,op=="ifft",budget);
            } else if(op=="permute") {
                p.permute(id,Permutation{precision,s.inputDims,s.order,real_data(a),real_data(c.get()),budget});
            } else if(op=="svdvals") {
                p.svdvals(id,Svdvals{precision,static_cast<std::size_t>(mxGetM(a)),static_cast<std::size_t>(mxGetN(a)),
                                    real_data(a),real_data(c.get()),budget});
            } else if(op=="chol") {
                p.chol(id,Chol{precision,static_cast<std::size_t>(mxGetM(a)),s.lower,real_data(a),real_data(c.get()),budget});
            } else {
                const auto* b=prhs[3];
                const std::size_t m=mxGetM(a), n=mxGetN(b);
                if(op=="gemm") p.gemm(id,Gemm(precision,m,n,mxGetN(a),real_data(a),real_data(b),real_data(c.get()),budget));
                else p.trsm(id,Trsm{precision,m,n,s.lower,real_data(a),real_data(b),real_data(c.get()),budget});
            }
            plhs[0]=c.release();
            return;
        }
    }
    throw std::runtime_error("Requested provider device is absent, ambiguous, or outside this process allocation.");
}
}
void mexFunction(int nlhs,mxArray* plhs[],int nrhs,const mxArray* prhs[]) {
    // Leave the C++ catch scope before MATLAB's nonlocal error transfer.
    char message[2048]={};
    try { run(nlhs,plhs,nrhs,prhs); return; }
    catch(const std::exception& e){std::snprintf(message,sizeof(message),"%s",e.what());}
    catch(...){std::snprintf(message,sizeof(message),"Unexpected vendor provider failure.");}
    mexErrMsgIdAndTxt("NeuroFreq:VendorGPU","%s",message);
}
