// Test the adapter's column-major to row-major view on any C++ host. Darwin
// additionally calls the actual MPS provider for each eligible visible device.
#include "../../vendor/nf_mps_layout.hpp"
#include <iostream>
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdlib>

using namespace nfvendor;

static void check(std::size_t m, std::size_t n, std::size_t k, const Device* gpu) {
    std::vector<float> a(m*k), b(k*n), expected(m*n,0), result(m*n,-999);
    for (std::size_t j=0; j<k; ++j)
        for (std::size_t i=0; i<m; ++i)
            a[i+m*j] = float(2*int(i)-3*int(j)+1);
    for (std::size_t j=0; j<n; ++j)
        for (std::size_t i=0; i<k; ++i)
            b[i+k*j] = float(3*int(i)+5*int(j)-2);
    // Independent MATLAB-style column-major product with an asymmetric shape.
    for (std::size_t j=0; j<n; ++j)
        for (std::size_t i=0; i<m; ++i)
            for (std::size_t t=0; t<k; ++t)
                expected[i+m*j] += a[i+m*t]*b[t+k*j];
    Gemm job{Precision::single,m,n,k,a.data(),b.data(),result.data()};
    if (gpu) {
#ifdef __APPLE__
        mps_gemm(gpu->id,job);
#endif
    } else {
        MpsLayout plan(job);
        if (plan.left.bytes()!=b.size()*sizeof(float) || plan.right.bytes()!=a.size()*sizeof(float) ||
            plan.result.bytes()!=result.size()*sizeof(float))
            throw std::runtime_error("Incorrect input or output strides");
        const auto left=static_cast<const float*>(plan.leftData), right=static_cast<const float*>(plan.rightData);
        // A host implementation of MPS's documented, non-transposed row-major ABI.
        for (std::size_t i=0; i<plan.result.rows; ++i)
            for (std::size_t j=0; j<plan.result.columns; ++j) {
                float v=0;
                for (std::size_t t=0; t<plan.left.columns; ++t)
                    v+=left[i*plan.left.columns+t]*right[t*plan.right.columns+j];
                result[i*plan.result.columns+j]=v;
            }
    }
    if (result!=expected) throw std::runtime_error("Rectangular GEMM differs from column-major reference");
}

static void cases(const Device* d) {
    check(2,5,3,d);
    check(5,2,3,d);
    check(3,4,1,d);
    check(1,4,5,d);
    check(7,1,2,d);
}

#ifdef __APPLE__
// Deliberately poison the unused triangle: a layout-convention error must
// not accidentally pass because the stored coefficient matrix is symmetric.
static void solvers(const Device& d) {
    for(bool lower:{false,true}) {
        const float a[]={4,lower?2.f:37.f,lower?41.f:2.f,5};
        const float expectedFactor[]={2,lower?1.f:0.f,lower?0.f:1.f,2};
        float factor[4]={},out[6]={};
        if(d.chol) {
            mps_chol(d.id,Chol{Precision::single,2,lower,a,factor,32.0*1024*1024});
            for(int i=0;i<4;++i) if(std::fabs(factor[i]-expectedFactor[i])>1e-5f)
                throw std::runtime_error("Wrong MPS Cholesky orientation or triangle");
            float bad[]={1,2,2,1}; bool refused=false;
            try{mps_chol(d.id,Chol{Precision::single,2,lower,bad,factor,32.0*1024*1024});}
            catch(const std::exception&){refused=true;}
            if(!refused) throw std::runtime_error("MPS nonpositive pivot status lost");
        }
        if(d.trsm) {
            const float triangular[]={2,lower?1.f:39.f,lower?42.f:1.f,2};
            const float x[]={1,2,3,1,-1,4};
            float b[6];
            for(int col=0;col<3;++col) {
                b[2*col]=2*x[2*col]+(lower?0:x[2*col+1]);
                b[2*col+1]=2*x[2*col+1]+(lower?x[2*col]:0);
            }
            mps_trsm(d.id,Trsm{Precision::single,2,3,lower,triangular,b,out,32.0*1024*1024});
            if(!std::equal(out,out+6,x)) throw std::runtime_error("Wrong MPS right-side triangular solve");
            bool refused=false;
            try{mps_trsm(d.id,Trsm{Precision::single,2,3,lower,triangular,b,out,40});}
            catch(const std::exception&){refused=true;}
            if(!refused) throw std::runtime_error("MPS out-of-place solve exceeded the supplied budget");
        }
    }
}
#endif

int main(int argc,char** argv) {
    try {
        const bool requireSolvers=argc==2 && std::string(argv[1])=="--require-solvers";
        const bool require=requireSolvers || (argc==2 && std::string(argv[1])=="--require-device");
        if (argc>1 && !require) throw std::runtime_error("Expected --require-device, --require-solvers, or no argument");
        cases(nullptr);
        bool rejected=false;
        try {
            MpsView{std::numeric_limits<std::size_t>::max(),2}.bytes();
        } catch (const std::runtime_error&) { rejected=true; }
        if (!rejected) throw std::runtime_error("Overflowing MPS dimensions accepted");
        std::cout<<"PASS: five packed rectangular row-major views; checked byte counts.\n";
        std::size_t tested=0, testedSolvers=0;
#ifdef __APPLE__
        for (const auto& device:mps_devices()) {
            if (!(device.maxAllocationBytes>0 && device.recommendedAvailableBytes>0)) continue;
            cases(&device);
            solvers(device);
            if(device.chol && device.trsm) {
                ++testedSolvers;
                std::cout<<"PASS: FP32 upper/lower MPS Cholesky, indefinite status, rectangular TRSM and budget on "<<device.name<<"."<<std::endl;
            }
            ++tested;
            std::cout<<"PASS: native MPS SGEMM on "<<device.name<<" ("<<device.id<<").\n";
        }
#endif
        if(requireSolvers && !testedSolvers) throw std::runtime_error("No MPS device completed both native solvers");
        if (!tested && require) throw std::runtime_error("No eligible physical MPS device was tested");
        if (!tested) std::cout<<"SKIP: physical MPS execution.\n";
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return EXIT_FAILURE;
    }
}
