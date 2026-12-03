function mi = hnf_mi_kernel(phas, pow, nbin, varargin)
% HNF_MI_KERNEL  Select the native or interpreted modulation-index evaluator.
%
% phas is in radians and pow supplies nonnegative weights on the same grid.
% Return one normalized, dimensionless modulation index for each column over
% axis one. nbin gives the number of equal angular bins.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,3,1); %#ok<NASGU>
use_mex = args{1};
if inputCount < 4 || isempty(use_mex)
    use_mex = true;
end

mi = hnf_pac_metric(use_mex,@hnf_mi_mex,@hnf_mi_vec,phas,pow,nbin);
end
