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
#include <stdexcept>
#include <utility>

namespace {
using namespace nfvendor;
struct Provider {
    const char* name;
    std::vector<Device> (*probe)();
    void (*multiply)(const std::string&,const Gemm&);
};
const Provider providers[]={
    {"cublas",cuda_devices,cuda_gemm},{"rocblas",hip_devices,hip_gemm},
    {"clblast",cl_devices,cl_gemm},
#ifdef __APPLE__
    {"mps",mps_devices,mps_gemm},
#endif
};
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
        mxArray* ops=mxCreateCellMatrix(1,1);mxSetCell(ops,0,mxCreateString("gemm"));mxSetField(out,i,"executionOps",ops);
        mxSetField(out,i,"usable",mxCreateLogicalScalar(true));
    }
    return out;
}
void run(int nlhs,mxArray* plhs[],int nrhs,const mxArray* prhs[]) {
    if(nrhs<1||nlhs<1) throw std::invalid_argument("Request an output and specify abi, probe, or gemm.");
    const std::string op=text(prhs[0]);
    if(op=="abi" && nrhs==1 && nlhs==1){plhs[0]=mxCreateString("nf-vendor-gemm-v1");return;}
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
    if(op!="gemm"||(nrhs!=4&&nrhs!=5)||nlhs!=1)
        throw std::invalid_argument("Use C=hnf_vendor_gpu_mex('gemm',deviceId,A,B[,budgetBytes]).");
    const std::string id=text(prhs[1]);
    const mxArray* a=prhs[2];const mxArray* b=prhs[3]; const auto cls=mxGetClassID(a);
    if((cls!=mxSINGLE_CLASS&&cls!=mxDOUBLE_CLASS)||mxGetClassID(b)!=cls||mxIsSparse(a)||mxIsSparse(b)||
       mxIsComplex(a)||mxIsComplex(b)||mxIsEmpty(a)||mxIsEmpty(b)||
       mxGetNumberOfDimensions(a)!=2||mxGetNumberOfDimensions(b)!=2||mxGetN(a)!=mxGetM(b))
        throw std::invalid_argument("GEMM needs nonempty dense real matrices of the same single/double class with matching inner dimensions.");
    const size_t m=mxGetM(a),n=mxGetN(b),k=mxGetN(a),width=cls==mxSINGLE_CLASS?4:8;
    if(m>std::numeric_limits<size_t>::max()/width/n)
        throw std::overflow_error("Output matrix dimensions exceed the host address space.");
    double budget=std::numeric_limits<double>::infinity();
    if(nrhs==5) {
        if(!mxIsDouble(prhs[4])||mxIsComplex(prhs[4])||mxIsSparse(prhs[4])||mxGetNumberOfElements(prhs[4])!=1)
            throw std::invalid_argument("budgetBytes must be a scalar double.");
        budget=mxGetScalar(prhs[4]);
        if(!std::isfinite(budget)||budget<=0) throw std::invalid_argument("budgetBytes must be finite and positive.");
    }
    for(const auto& p:providers){
        if(id.compare(0,std::string(p.name).size()+1,std::string(p.name)+"-")!=0) continue;
        for(const auto& d:inventory(p)) if(d.id==id) {
            if(cls==mxDOUBLE_CLASS&&(!d.fp64Known||!d.fp64)) throw std::invalid_argument("Device has no qualified FP64 GEMM.");
            const double peak=double(width)*(double(m)*k+double(k)*n+double(m)*n);
            if(std::isfinite(d.freeBytes)) budget=std::min(budget,d.freeBytes);
            if(std::isfinite(d.recommendedAvailableBytes)) budget=std::min(budget,d.recommendedAvailableBytes);
            if(std::isfinite(d.totalBytes)) budget=std::min(budget,d.totalBytes);
            const double largest=width*std::max({double(m)*k,double(k)*n,double(m)*n});
            if(peak>budget || (std::isfinite(d.maxAllocationBytes)&&largest>d.maxAllocationBytes))
                throw std::runtime_error("Matrix storage exceeds the device allocation budget.");
            mxArray* c=mxCreateNumericMatrix(m,n,cls,mxREAL);
            try {
                if(!device_allowed(d)) throw std::runtime_error("Process allocation changed before execution.");
                p.multiply(id,Gemm(cls==mxSINGLE_CLASS?Precision::single:Precision::dbl,m,n,k,
                                   mxGetData(a),mxGetData(b),mxGetData(c),budget));
            } catch(...){mxDestroyArray(c);throw;}
            plhs[0]=c;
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
