// Test the adapter's column-major to row-major view on any C++ host. Darwin
// additionally calls the actual MPS provider for each eligible visible device.
#include "../../vendor/nf_mps_layout.hpp"
#include <iostream>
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

int main(int argc,char** argv) {
    try {
        const bool require=argc==2 && std::string(argv[1])=="--require-device";
        if (argc>1 && !require) throw std::runtime_error("Expected --require-device or no argument");
        cases(nullptr);
        bool rejected=false;
        try {
            MpsView{std::numeric_limits<std::size_t>::max(),2}.bytes();
        } catch (const std::runtime_error&) { rejected=true; }
        if (!rejected) throw std::runtime_error("Overflowing MPS dimensions accepted");
        std::cout<<"PASS: five packed rectangular row-major views; checked byte counts.\n";
        std::size_t tested=0;
#ifdef __APPLE__
        for (const auto& device:mps_devices()) {
            if (!(device.maxAllocationBytes>0 && device.recommendedAvailableBytes>0)) continue;
            cases(&device);
            ++tested;
            std::cout<<"PASS: native MPS SGEMM on "<<device.name<<" ("<<device.id<<").\n";
        }
#endif
        if (!tested && require) throw std::runtime_error("No eligible physical MPS device was tested");
        if (!tested) std::cout<<"SKIP: physical MPS execution.\n";
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return EXIT_FAILURE;
    }
}
