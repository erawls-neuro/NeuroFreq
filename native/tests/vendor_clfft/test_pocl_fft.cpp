// Use genuine clFFT and a PoCL CPU for isolated host-to-host numerical tests.
// The fixture identity/headroom cannot be enabled in the production MEX.
#define NF_CLBLAST_TEST_POCL_CPU 1
#include "../../vendor/nf_clblast.cpp"
#include <complex>
#include <iostream>
#include <cassert>

template<class T> void compare(const std::string& id,std::size_t n,std::size_t batches,bool inverse,bool realInput) {
    using namespace nfvendor;
    std::vector<T> re(n*batches),im(n*batches),ore(n*batches),oim(n*batches);
    for (std::size_t i=0;i<re.size();++i) {
        re[i]=T(std::sin(.31*i)+.1); im[i]=T(std::cos(.27*i)-.3);
    }
    Fft job={sizeof(T)==4?Precision::single:Precision::dbl,n,batches,inverse,re.data(),
             realInput?nullptr:im.data(),ore.data(),oim.data(),128.0*1024*1024};
    cl_fft(id,job);
    const double pi=std::acos(-1.0);
    for (std::size_t b=0;b<batches;++b) for (std::size_t k=0;k<n;++k) {
        std::complex<double> expected=0;
        for (std::size_t i=0;i<n;++i) {
            const auto j=i+b*n;
            const double angle=(inverse?2:-2)*pi*k*i/n;
            expected+=std::complex<double>(re[j],realInput?0:im[j])*std::polar(1.,angle);
        }
        if (inverse) expected/=n;
        const auto j=k+b*n;
        const double error=std::abs(std::complex<double>(ore[j],oim[j])-expected);
        if (!(error<(sizeof(T)==4?3e-6:5e-13)*n)) throw std::runtime_error("clFFT disagreed with explicit DFT");
    }
    job.budgetBytes=2.0*sizeof(T)*n*batches-1;
    bool denied=false;
    try { cl_fft(id,job); } catch (const std::runtime_error& e) {
        denied=std::string(e.what()).find("capacity")!=std::string::npos;
    }
    if (!denied) throw std::runtime_error("clFFT accepted less than its live operands");
}
int main() {
    const auto list=nfvendor::clfft_devices();
    if (list.size()!=1 || !list[0].fp64) throw std::runtime_error("Expected one FP64-capable PoCL fixture device and clFFT 2.x");
    for (bool inverse:{false,true}) for (bool realInput:{false,true}) {
        compare<float>(list[0].id,30,3,inverse,realInput);
        compare<double>(list[0].id,45,2,inverse,realInput);
    }
    std::cout<<"PASS clFFT planar FP32/FP64, rectangular batches, mixed-radix forward/inverse, real inputs and workspace limits.\n";
}
