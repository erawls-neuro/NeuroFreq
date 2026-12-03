// Portable factor postprocessing and singular-diagonal checks shared by vendor adapters.
#ifndef NF_SOLVER_CHECKS_HPP
#define NF_SOLVER_CHECKS_HPP
#include "nf_vendor.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace nfvendor {
template<class T> inline void finish_chol(const Chol& j) {
    const T* input=static_cast<const T*>(j.a); T* output=static_cast<T*>(j.c);
    T scale=0;
    for(std::size_t i=0;i<j.n;++i) scale=std::max(scale,std::abs(input[i+i*j.n]));
    // The factor's squared pivot has the units of the original matrix. Near
    // n*epsilon times its diagonal scale, changing reduction order can flip
    // a definiteness decision. Let the CPU resolve that decision. Taking
    // square roots before multiplying avoids overflow on extreme inputs.
    const long double floor=std::sqrt(static_cast<long double>(scale))*
        std::sqrt(32.L*j.n*std::numeric_limits<T>::epsilon());
    for(std::size_t col=0;col<j.n;++col) {
        const T diag=output[col*j.n+col];
        if(!(diag>floor) || !std::isfinite(diag))
            throw std::runtime_error("Marginal Cholesky pivot requires CPU reference");
        T* column=output+col*j.n;
        if(j.lower) std::fill(column,column+col,T(0));
        else std::fill(column+col+1,column+j.n,T(0));
    }
}

template<class T> inline void check_trsm_diagonal(const Trsm& j) {
    const T* a=static_cast<const T*>(j.a);
    // TRSM has no LAPACK INFO argument. A zero on the diagonal requires the
    // interpreter's singular-system behavior, including its warning policy.
    for(std::size_t i=0;i<j.n;++i)
        if(!std::isfinite(a[i+i*j.n]) || a[i+i*j.n]==T(0))
            throw std::runtime_error("Singular or nonfinite triangular diagonal");
}
}
#endif
