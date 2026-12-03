#include <cstdlib>
#include <cstdio>
#include <cstdint>
#include <cstring>
template<class T> int store(T v,size_t sz,void*out,size_t*actual){if(actual)*actual=sizeof(v);if(out){if(sz<sizeof(v))return -30;memcpy(out,&v,sizeof(v));}return 0;}
int data(const void*src,size_t n,size_t sz,void*out,size_t*actual){if(actual)*actual=n;if(out){if(sz<n)return -30;memcpy(out,src,n);}return 0;}
extern "C" {
int clGetPlatformIDs(unsigned,void**p,unsigned*n){if(n)*n=1;if(p)*p=(void*)1;return 0;}
int clGetPlatformInfo(void*,unsigned,size_t sz,void*out,size_t*a){return data("OpenCL",7,sz,out,a);}
int clGetDeviceIDs(void*,uint64_t,unsigned,void**d,unsigned*n){if(n)*n=3;if(d){d[0]=(void*)1;d[1]=(void*)2;d[2]=(void*)3;}return 0;}
int clGetDeviceInfo(void*h,unsigned k,size_t sz,void*out,size_t*a) {
  unsigned i=(uintptr_t)h;
  unsigned char raw[16]={};raw[15]=i; unsigned p[4]={0,i,0,0};
  const char*e=std::getenv("NO_UUID")?"cl_khr_pci_bus_info":"cl_khr_device_uuid cl_khr_pci_bus_info";
  switch(k){
  case 0x1030:return data(e,strlen(e)+1,sz,out,a);
  case 0x1001:return store(0x10deu,sz,out,a);
  case 0x106a:return data(raw,16,sz,out,a);
  case 0x410f:return data(p,sizeof(p),sz,out,a);
  case 0x102b:return data("Fake",5,sz,out,a);case 0x102c:return data("NVIDIA",7,sz,out,a);case 0x102d:return data("test",5,sz,out,a);
  default:return -30;
 }}
void* clCreateContext(void*,unsigned,void*const*d,void*,void*,int*e){FILE*f=fopen(getenv("LOG_CTX"),"a");if(!f)abort();fprintf(f,"%zu\n",(size_t)*d);fclose(f);*e=-33;return nullptr;}
#define STUB(n) void cl##n(){abort();}
STUB(CreateCommandQueue) STUB(CreateBuffer) STUB(CreateProgramWithSource) STUB(BuildProgram) STUB(GetProgramBuildInfo)
STUB(CreateKernel) STUB(SetKernelArg) STUB(EnqueueNDRangeKernel) STUB(EnqueueWriteBuffer) STUB(EnqueueReadBuffer) STUB(EnqueueCopyBuffer)
STUB(ReleaseContext) STUB(ReleaseCommandQueue) STUB(ReleaseMemObject) STUB(ReleaseProgram) STUB(ReleaseKernel)
}
