#ifndef HNF_MEX_ARRAY_H
#define HNF_MEX_ARRAY_H

#include "mex.h"

/* Kernels that index mxGetPr as contiguous real doubles must exclude
 * complex storage and sparse indexing. Shape, finiteness and minimum
 * dimension constraints remain in each operation's own argument checks. */
static inline int hnf_full_real_double(const mxArray *array)
{
    return mxIsDouble(array) && !mxIsComplex(array) && !mxIsSparse(array);
}

#endif
