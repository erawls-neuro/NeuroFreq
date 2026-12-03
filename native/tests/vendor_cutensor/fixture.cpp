// Minimal cuTENSOR v2 C ABI test double. The independent index calculation
// interprets actual descriptors supplied by NF. A CPU process owns all data.
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>
struct Tensor {std::vector<std::int64_t> extent; int type;};
struct Op {Tensor a,b; std::vector<std::int32_t> order;};
using Desc=void*;
extern "C" {
static int s,d;
Desc CUTENSOR_COMPUTE_DESC_32F=&s, CUTENSOR_COMPUTE_DESC_64F=&d;
std::size_t cutensorGetVersion(){return 20002;}
int cutensorCreate(Desc* out){*out=new int(1);return 0;}
int cutensorDestroy(Desc h){delete static_cast<int*>(h);return 0;}
int cutensorCreateTensorDescriptor(Desc,Desc* t,std::uint32_t rank,const std::int64_t* e,const std::int64_t* stride,int dtype,std::uint32_t align){
    if(rank<2 || stride || (dtype!=0 && dtype!=1) || align!=128) return 1;
    *t=new Tensor{{e,e+rank},dtype};return 0;
}
int cutensorDestroyTensorDescriptor(Desc p){delete static_cast<Tensor*>(p);return 0;}
int cutensorCreatePermutation(Desc,Desc* out,Desc a,const std::int32_t* ma,int identity,Desc b,const std::int32_t* mb,Desc compute){
    auto& x=*static_cast<Tensor*>(a);auto& y=*static_cast<Tensor*>(b);
    if(identity!=1 || x.type!=y.type || compute!=(x.type?&d:&s)) return 1;
    for(std::size_t i=0;i<x.extent.size();++i)
        if(ma[i]!=static_cast<int>(i) || y.extent[i]!=x.extent.at(mb[i])) return 1;
    *out=new Op{x,y,{mb,mb+x.extent.size()}};return 0;
}
int cutensorDestroyOperationDescriptor(Desc h){delete static_cast<Op*>(h);return 0;}
int cutensorCreatePlanPreference(Desc,Desc* pref,int algo,int jit){
    if(algo!=-1 || jit!=0)return 1;
    *pref=new int(1);return 0;
}
int cutensorDestroyPlanPreference(Desc p){delete static_cast<int*>(p);return 0;}
int cutensorCreatePlan(Desc,Desc* p,Desc op,Desc,std::uint64_t workspace){
    if(workspace)return 1;
    *p=new Op(*static_cast<Op*>(op));return 0;
}
int cutensorDestroyPlan(Desc p){delete static_cast<Op*>(p);return 0;}
int cutensorPermute(Desc,Desc plan,const void* alpha,const void* x,void* y,Desc stream){
    const auto& op=*static_cast<Op*>(plan);const std::size_t rank=op.order.size();
    if(stream || (op.a.type ? *static_cast<const double*>(alpha) : *static_cast<const float*>(alpha))!=1) return 1;
    std::vector<std::size_t> strides(rank,1);
    for(std::size_t i=1;i<rank;++i)strides[i]=strides[i-1]*op.a.extent[i-1];
    const auto width=op.a.type?sizeof(double):sizeof(float);
    for(std::size_t i=0;i<strides.back()*op.a.extent.back();++i){
        auto remaining=i;std::size_t from=0;
        for(std::size_t axis=0;axis<rank;++axis){
            from+=(remaining%op.b.extent[axis])*strides[op.order[axis]];
            remaining/=op.b.extent[axis];
        }
        std::memcpy(static_cast<char*>(y)+i*width,static_cast<const char*>(x)+from*width,width);
    }
    return 0;
}
}
