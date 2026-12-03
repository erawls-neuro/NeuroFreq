function [rho, pval] = hnf_clcorr_kernel(alpha, x, varargin)
% HNF_CLCORR_KERNEL  Select the native or interpreted circular-linear correlation evaluator.
%
% alpha contains angles in radians and x contains matched real observations.
% Correlate over the first axis of each series. Output rho is dimensionless
% and pval is the approximate chi-square tail probability.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,1); %#ok<NASGU>
use_mex = args{1};
if inputCount < 3 || isempty(use_mex)
    use_mex = true;
end

[rho,pval] = hnf_pac_metric(use_mex,@hnf_circ_corrcl_mex,@hnf_circ_corrcl_vec,alpha,x);
end
