// Native vendor math interface. Host buffers are dense real column-major arrays.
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
// No vendor type, MATLAB allocation or persistent context crosses these boundaries.
// Probe returns an empty vector if the runtime/library is absent. Other errors may
// throw std::runtime_error. Execute must re-resolve a unique stable device ID.
std::vector<Device> cuda_devices();
void cuda_gemm(const std::string& id,const Gemm& job);
std::vector<Device> hip_devices();
void hip_gemm(const std::string& id,const Gemm& job);
std::vector<Device> cl_devices();
void cl_gemm(const std::string& id,const Gemm& job);
std::vector<Device> mps_devices();
void mps_gemm(const std::string& id,const Gemm& job);
}
#endif
