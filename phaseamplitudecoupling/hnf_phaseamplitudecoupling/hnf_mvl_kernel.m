function mvl = hnf_mvl_kernel(phas, pow, varargin)
% HNF_MVL_KERNEL  Select the native or interpreted mean-vector-length evaluator.
%
% phas contains radians and pow the weights on the same sample grid. Return
% the magnitude of the mean weighted unit phasor over the first axis, in the
% units of the weights.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,1); %#ok<NASGU>
use_mex = args{1};
if inputCount < 3 || isempty(use_mex)
    use_mex = true;
end

mvl = hnf_pac_metric(use_mex,@hnf_mvl_mex,@hnf_mvl_vec,phas,pow);
end
