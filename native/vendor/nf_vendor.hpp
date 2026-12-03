// Native vendor math interface. Host buffers use MATLAB column-major order and the declared precision.
// Adapters own their temporary device resources and complete transfers before return.
#ifndef NF_VENDOR_HPP
#define NF_VENDOR_HPP
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace nfvendor {
struct Device {
    std::string id, name, vendor, architecture, backend, platform, driver;
    std::string uuid, rocrUuid, pciBusId, computeCapability, idSource;
    std::string memoryDomain = "unknown";
    double totalBytes = NAN_VALUE(), freeBytes = NAN_VALUE(), maxAllocationBytes = NAN_VALUE();
    double recommendedAvailableBytes = NAN_VALUE(), computeUnits = NAN_VALUE();
    bool fp64 = false, fp64Known = true;
    bool chol = false, svdvals = false; // Optional factorization operations.
    bool transpose2D = false; // Optional matrix transpose on a BLAS endpoint.
    bool cgemm = false; // Complex single/double BLAS entry points are callable.
    bool trsm = false;  // Optional BLAS triangular solve entry points on this device.
    // Must identify the actual provider library/version in addition to its driver.
    std::string library;
    static double NAN_VALUE() { return std::numeric_limits<double>::quiet_NaN(); }
};
enum class Precision { single, dbl };
struct Gemm {
    Precision precision;
    std::size_t m, n, k;
    const void* a; // m x k
    const void* b; // k x n
    void* c;       // m x n
    double budgetBytes;
    Gemm(Precision p, std::size_t rows, std::size_t cols, std::size_t inner,
         const void* left, const void* right, void* out,
         double budget=std::numeric_limits<double>::infinity())
        : precision(p),m(rows),n(cols),k(inner),a(left),b(right),c(out),budgetBytes(budget) {}
};
// Complex GEMM accepts separate host planes. An omitted imaginary input plane
// represents real storage in a mixed real/complex product of matching precision.
struct ComplexGemm {
    Precision precision;
    std::size_t m,n,k;
    const void *ar,*ai,*br,*bi;
    void *cr,*ci;
    double budgetBytes;
};
void cuda_cgemm(const std::string& id,const ComplexGemm& job);
void hip_cgemm(const std::string& id,const ComplexGemm& job);
void cl_cgemm(const std::string& id,const ComplexGemm& job);
// FFT transforms each contiguous column. Providers handle packing and scaling
// to return the interpreter's normalized inverse. Real inputs omit imag.
struct Fft {
    Precision precision;
    std::size_t length, batch;
    bool inverse;
    const void *real, *imag;
    void *outReal, *outImag;
    double budgetBytes;
};
// Cholesky writes a complete host factor with the unused triangle zeroed.
// Positive INFO raises an exception so the host supplies its native p/factor.
struct Chol {
    Precision precision;
    std::size_t n;
    bool lower;
    const void* a;
    void* c;
    double budgetBytes;
};
// Singular values only, in descending order. Input m-by-n is tall or square;
// the adapter owns temporary device data and reports driver convergence failures.
struct Svdvals {
    Precision precision;
    std::size_t m,n;
    const void* a;
    void* s;
    double budgetBytes;
};
// Left triangular solve op(A)*C=B, with op(A)=A and a non-unit diagonal.
struct Trsm {
    Precision precision;
    std::size_t n, nrhs;
    bool lower;
    const void *a, *b;
    void* c;
    double budgetBytes;
};
// Axis j of the result takes axis order[j] (zero-based) of the input.
// The MEX includes trailing singleton dimensions explicitly in dims.
struct Permutation {
    Precision precision;
    std::vector<std::size_t> dims, order;
    const void* input;
    void* output;
    double budgetBytes;
};
std::vector<Device> cutensor_devices();
void cl_permute(const std::string& id,const Permutation& job);
void cutensor_permute(const std::string& id,const Permutation& job);
// No vendor type, MATLAB allocation or persistent context crosses these boundaries.
// Probe returns an empty vector if the runtime/library is absent. Other errors may
// throw std::runtime_error. Execute must re-resolve a unique stable device ID.
std::vector<Device> cuda_devices();
void cuda_gemm(const std::string& id,const Gemm& job);
std::vector<Device> hip_devices();
void hip_gemm(const std::string& id,const Gemm& job);
std::vector<Device> cufft_devices(), rocfft_devices(), clfft_devices();
void cuda_fft(const std::string& id,const Fft& job);
void hip_fft(const std::string& id,const Fft& job);
void cl_fft(const std::string& id,const Fft& job);
std::vector<Device> cusolver_devices(), rocsolver_devices();
void cuda_chol(const std::string& id,const Chol& job);
void hip_chol(const std::string& id,const Chol& job);
void cl_trsm(const std::string& id,const Trsm& job);
void cuda_svdvals(const std::string& id,const Svdvals& job);
void hip_svdvals(const std::string& id,const Svdvals& job);
void cuda_trsm(const std::string& id,const Trsm& job);
void hip_trsm(const std::string& id,const Trsm& job);
std::vector<Device> cl_devices();
void cl_gemm(const std::string& id,const Gemm& job);
std::vector<Device> mps_devices();
void mps_chol(const std::string& id,const Chol& job);
void mps_trsm(const std::string& id,const Trsm& job);
void mps_gemm(const std::string& id,const Gemm& job);
}
#endif
