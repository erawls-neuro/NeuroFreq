// Apple's native OpenCL and Metal APIs return the same IOKit registry entry ID.
// Only a matching Metal device may supply its own current working-set guidance.
#ifndef NF_OPENCL_METAL_HPP
#define NF_OPENCL_METAL_HPP
#include "nf_vendor.hpp"
namespace nfvendor {
bool metal_opencl_capacity(std::uint64_t registry,Device& device);
}
#endif
