// A column-major M-by-K matrix is already the row-major transpose K-by-M.
// These descriptors permit MPS to compute C^T = B^T A^T in the caller's layout.
#ifndef NF_MPS_LAYOUT_HPP
#define NF_MPS_LAYOUT_HPP
#include "nf_vendor.hpp"
#include <limits>
#include <stdexcept>

namespace nfvendor {
struct MpsView {
    std::size_t rows, columns;
    std::size_t bytes() const {
        const auto max = std::numeric_limits<std::size_t>::max();
        if (!rows || !columns || columns > max / sizeof(float) ||
            rows > max / (columns * sizeof(float)))
            throw std::runtime_error("Invalid MPS matrix dimensions");
        return rows * columns * sizeof(float);
    }
};

struct MpsLayout {
    // The left operand points to B, right points to A, and result points to C.
    MpsView left, right, result;
    const void *leftData, *rightData;
    explicit MpsLayout(const Gemm& job)
        : left{job.n, job.k}, right{job.k, job.m}, result{job.n, job.m},
          leftData(job.b), rightData(job.a) {
        if (job.precision != Precision::single || !leftData || !rightData || !job.c)
            throw std::runtime_error("MPS requires full real FP32 matrices");
    }
};
}
#endif
