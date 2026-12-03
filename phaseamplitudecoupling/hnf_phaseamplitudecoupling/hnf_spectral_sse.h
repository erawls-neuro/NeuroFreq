/* Shared robust SSE accumulator for the native spectral objective functions.
 * Initialize nf_sse to {0,0}, add one residual per bin, then recover one
 * double sum with nf_sse_value after all residuals have been consumed. */
#ifndef HNF_SPECTRAL_SSE_H
#define HNF_SPECTRAL_SSE_H

#include <float.h>
#include <math.h>

/* The spectral solvers use these native objectives only for robust
 * arithmetic. A residual smaller than sqrt(DBL_MIN) can have a square
 * that rounds to zero, even when the sum over the spectrum is finite
 * and representable. Store those squares in units of 2^-1024. */
typedef struct {
    double ordinary;
    double small;
} nf_sse;

static inline void nf_sse_add(nf_sse *sum, double residual)
{
    if (fabs(residual) < sqrt(DBL_MIN)) {
        double scaled = residual * ldexp(1.0,512);
        sum->small += scaled * scaled;
    } else {
        sum->ordinary += residual * residual;
    }
}

static inline double nf_sse_value(nf_sse sum)
{
    return sum.ordinary + ldexp(sum.small,-1024);
}

#endif
