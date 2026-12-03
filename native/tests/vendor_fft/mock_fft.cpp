// Synthetic cuFFT and AMD hipFFT/rocFFT ABIs. Distinct plan representations
// catch accidentally using NVIDIA's integer handle on AMD. The reference DFT
// inside the fixture also exercises forward direction and batch boundaries.
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <vector>
#include <map>
namespace {
template<class T> struct Pair { T x,y; };
struct Plan { int n=0,batch=0,type=0; bool automatic=true,bound=false; };
std::map<int,Plan> cuda;
int hipLive=0;
int make(Plan* p,int n,int type,int batch,std::size_t* bytes) {
    if(!p || p->automatic || n<=0 || batch<=0 || (type!=0x29 && type!=0x69)) return 2;
    if(std::getenv("NF_TEST_PLAN_FAIL")) return 3;
    p->n=n; p->type=type; p->batch=batch; *bytes=256; return 0;
}
template<class T> int execute(Plan* p,Pair<T>* in,Pair<T>* out,int sign) {
    if(!p || !p->bound || !in || out!=in || (sign!=1 && sign!=-1) ||
       p->type!=(sizeof(T)==4?0x29:0x69) || std::getenv("NF_TEST_FFT_FAIL")) return 4;
    const double tau=2*std::acos(-1.0);
    for(int b=0;b<p->batch;++b) {
        std::vector<Pair<T>> src(in+b*p->n,in+(b+1)*p->n);
        for(int k=0;k<p->n;++k) {
            double re=0,im=0;
            for(int i=0;i<p->n;++i){
                double phase=sign*tau*k*i/p->n;
                re+=src[i].x*std::cos(phase)-src[i].y*std::sin(phase);
                im+=src[i].x*std::sin(phase)+src[i].y*std::cos(phase);
            }
            out[b*p->n+k]={T(re),T(im)};
        }
    }
    return 0;
}
}
extern "C" {
int nf_fft_live(){return hipLive+static_cast<int>(cuda.size());}
int cufftGetVersion(int* v){*v=11002;return 0;}
int cufftCreate(int* id){static int i=0;*id=++i;cuda[*id]=Plan{};return 0;}
int cufftSetAutoAllocation(int id,int v){cuda.at(id).automatic=v!=0;return 0;}
int cufftMakePlan1d(int id,int n,int t,int b,std::size_t* w){return make(&cuda.at(id),n,t,b,w);}
int cufftSetWorkArea(int id,void* work){cuda.at(id).bound=work!=nullptr;return work?0:1;}
int cufftExecC2C(int id,Pair<float>* a,Pair<float>* b,int s){return execute(&cuda.at(id),a,b,s);}
int cufftExecZ2Z(int id,Pair<double>* a,Pair<double>* b,int s){return execute(&cuda.at(id),a,b,s);}
int cufftDestroy(int id){return cuda.erase(id)==1?0:1;}
int hipfftGetVersion(int* v){*v=10012;return 0;}
int hipfftCreate(Plan** p){*p=new Plan;++hipLive;return 0;}
int hipfftSetAutoAllocation(Plan* p,int v){p->automatic=v!=0;return 0;}
int hipfftMakePlan1d(Plan* p,int n,int t,int b,std::size_t* w){return make(p,n,t,b,w);}
int hipfftSetWorkArea(Plan* p,void* work){p->bound=work!=nullptr;return work?0:1;}
int hipfftExecC2C(Plan* p,Pair<float>* a,Pair<float>* b,int s){return execute(p,a,b,s);}
int hipfftExecZ2Z(Plan* p,Pair<double>* a,Pair<double>* b,int s){return execute(p,a,b,s);}
int hipfftDestroy(Plan* p){delete p;--hipLive;return 0;}
// These symbols distinguish AMD's ABI from the NVIDIA build of hipFFT.
int rocfft_get_version_string(char* s,std::size_t n){std::snprintf(s,n,"1.0-fixture");return 0;}
int rocfft_execute(void*,void**,void**,void*){return 0;}
}
