// Test-only implementation of the native ABI. The scripted transforms tag each
// plane, axis, direction and triangle so that MEX marshalling errors are visible.
// The real vendor suites separately check arithmetic on their library backends.
#include "../../vendor/nf_vendor.hpp"
#include <algorithm>
#include <complex>
#include <stdexcept>
namespace nfvendor {
namespace {
Device endpoint(const std::string& name) {
    Device d;
    d.backend=name; d.id=name+"-fixture"; d.library="test-math"; d.driver="fixture";
    d.uuid="0123456789abcdef0123456789abcdef"; d.fp64=true;
    d.chol=d.svdvals=name=="cusolver"; d.trsm=d.cgemm=name=="cublas"; d.freeBytes=1e7; d.maxAllocationBytes=d.freeBytes;
    return d;
}
template<class T> void planes(const Fft& j) {
    auto inReal=static_cast<const T*>(j.real),inImag=static_cast<const T*>(j.imag);
    auto outReal=static_cast<T*>(j.outReal),outImag=static_cast<T*>(j.outImag);
    for(std::size_t b=0;b<j.batch;++b) for(std::size_t n=0;n<j.length;++n) {
        const auto i=n+b*j.length;
        outReal[i]=inReal[i]+static_cast<T>(b);
        outImag[i]=(inImag?inImag[i]:T(0))+(j.inverse?-T(1):T(1))*static_cast<T>(n+1);
    }
}
template<class T> void complex_product(const ComplexGemm& j) {
    const auto *ar=static_cast<const T*>(j.ar), *ai=static_cast<const T*>(j.ai);
    const auto *br=static_cast<const T*>(j.br), *bi=static_cast<const T*>(j.bi);
    auto *cr=static_cast<T*>(j.cr), *ci=static_cast<T*>(j.ci);
    for(std::size_t y=0;y<j.n;++y) for(std::size_t x=0;x<j.m;++x) {
        std::complex<T> sum;
        for(std::size_t z=0;z<j.k;++z) {
            const auto a=x+j.m*z, b=z+j.k*y;
            sum+=std::complex<T>(ar[a],ai?ai[a]:0)*std::complex<T>(br[b],bi?bi[b]:0);
        }
        cr[x+j.m*y]=sum.real(); ci[x+j.m*y]=sum.imag();
    }
}
}
std::vector<Device> cufft_devices(){return {endpoint("cufft")};}
std::vector<Device> cusolver_devices(){return {endpoint("cusolver")};}
std::vector<Device> cuda_devices(){return {endpoint("cublas")};}
std::vector<Device> cutensor_devices(){return {endpoint("cutensor")};}
std::vector<Device> rocfft_devices(){return {};}
std::vector<Device> clfft_devices(){return {};}
std::vector<Device> rocsolver_devices(){return {};}
std::vector<Device> hip_devices(){return {};}
std::vector<Device> cl_devices(){return {};}
std::vector<Device> mps_devices(){return {};}
void cuda_fft(const std::string&,const Fft& j) {
    if(j.precision==Precision::single) planes<float>(j); else planes<double>(j);
}
void cuda_cgemm(const std::string&,const ComplexGemm& j) {
    if(j.precision==Precision::single) complex_product<float>(j); else complex_product<double>(j);
}
void cuda_chol(const std::string&,const Chol& j) {
    if(j.precision!=Precision::dbl) throw std::runtime_error("Double fixture input required");
    auto x=static_cast<const double*>(j.a);
    if(x[0]<0) throw std::runtime_error("Fixture nonpositive pivot");
    auto out=static_cast<double*>(j.c);
    for(std::size_t c=0;c<j.n;++c) for(std::size_t r=0;r<j.n;++r)
        out[r+c*j.n]=(j.lower?r>=c:r<=c)?x[r+c*j.n]:0;
}
void cuda_svdvals(const std::string&,const Svdvals& j) {
    if(j.precision!=Precision::dbl) throw std::runtime_error("Double fixture input required");
    auto a=static_cast<const double*>(j.a); auto s=static_cast<double*>(j.s);
    for(std::size_t i=0;i<j.n;++i) s[i]=a[i*(j.m+1)];
}
void cuda_trsm(const std::string&,const Trsm& j) {
    if(j.precision!=Precision::dbl) throw std::runtime_error("Double fixture input required");
    auto b=static_cast<const double*>(j.b); auto c=static_cast<double*>(j.c);
    for(std::size_t i=0;i<j.n*j.nrhs;++i) c[i]=b[i]+(j.lower?1:-1);
}
void cutensor_permute(const std::string&,const Permutation& j) {
    // This test uses a tensor filled with 1:numel(A). Scatter into exactly the
    // MEX-supplied output order, including extra singleton axes.
    std::size_t count=1;
    std::vector<std::size_t> strides(j.dims.size());
    for(std::size_t i=0;i<j.dims.size();++i){strides[i]=count; count*=j.dims[i];}
    if(j.precision!=Precision::dbl) throw std::runtime_error("Double fixture input required");
    auto src=static_cast<const double*>(j.input); auto dst=static_cast<double*>(j.output);
    for(std::size_t i=0;i<count;++i) {
        std::size_t sub=i,offset=0;
        for(auto axis:j.order){offset+=(sub%j.dims[axis])*strides[axis]; sub/=j.dims[axis];}
        dst[i]=src[offset];
    }
}
#define UNCALLED(fn,operation) void fn(const std::string&,const operation&) {throw std::runtime_error("Unexpected fixture operation");}
UNCALLED(hip_fft,Fft) UNCALLED(cl_fft,Fft) UNCALLED(hip_chol,Chol) UNCALLED(hip_svdvals,Svdvals)
UNCALLED(cuda_gemm,Gemm) UNCALLED(hip_gemm,Gemm) UNCALLED(cl_gemm,Gemm) UNCALLED(mps_gemm,Gemm)
UNCALLED(mps_chol,Chol) UNCALLED(mps_trsm,Trsm)
UNCALLED(hip_cgemm,ComplexGemm) UNCALLED(cl_cgemm,ComplexGemm)
UNCALLED(hip_trsm,Trsm) UNCALLED(cl_trsm,Trsm) UNCALLED(cl_permute,Permutation)
#undef UNCALLED
}
