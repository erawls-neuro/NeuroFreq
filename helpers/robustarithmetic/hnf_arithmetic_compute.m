function y = hnf_arithmetic_compute(op,a,b)
% HNF_ARITHMETIC_COMPUTE  Shared NF dispatch for full-array arithmetic.
%   Use hnf_arithmetic_compute(op,A,B) with mtimes, permute or ipermute.
%   Matrix products may use the active NF vendor-BLAS policy. General axis
%   permutations use the interpreter's original column-major operation.
%   The standalone robust-arithmetic distribution also supports loading
%   just this directory. In that case the original host operations apply.
if exist('nf_compute','file') == 2
    y = nf_compute(op,a,b);
    return
end
switch op
    case 'mtimes', y = a*b;
    case 'permute', y = permute(a,b);
    case 'ipermute', y = ipermute(a,b);
    otherwise, error('NeuroFreq:ComputeOperation','Expected mtimes, permute or ipermute.');
end
end
