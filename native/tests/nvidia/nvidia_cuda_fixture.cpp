#include <cstdlib>
#include <cstring>
#include <cstdio>
extern "C" {
int cuInit(unsigned){return 0;}
int cuDeviceGetCount(int*n){*n=std::getenv("TWO")?2:1;return 0;}
int cuDeviceGet(int*d,int i){*d=i?1:3;return 0;}
int cuDeviceGetAttribute(int* value,int,int){*value=std::getenv("OLDER")?6:8;return 0;}
int cuDeviceGetUuid_v2(void*out,int d){memset(out,0,16);((unsigned char*)out)[15]=std::getenv("BAD")?9:d;return 0;}
int cuDeviceGetUuid(void*out,int d){cuDeviceGetUuid_v2(out,d);if(std::getenv("MIG"))((unsigned char*)out)[0]=99;return 0;}
int cuDeviceGetPCIBusId(char*out,int n,int dev){snprintf(out,n,"0000:0%d:00.0",dev);return 0;}
}
