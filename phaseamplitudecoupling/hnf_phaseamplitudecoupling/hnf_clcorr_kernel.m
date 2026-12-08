function [rho, pval] = hnf_clcorr_kernel(alpha, x, varargin)
% HNF_CLCORR_KERNEL  Select the native or interpreted circular-linear correlation evaluator.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'standard'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,1); %#ok<NASGU>
use_mex = args{1};
if inputCount < 3 || isempty(use_mex)
    use_mex = true;
end

alpha_d = double(alpha);
x_d     = double(x);

if use_mex && hnf_arithmetic_enabled() && hnf_mex_available('hnf_circ_corrcl_mex')
    try
        [rho, pval] = hnf_circ_corrcl_mex(alpha_d, x_d);
    catch failure
        if ~hnf_mex_load_error(failure), rethrow(failure); end
        warning('clcorr_kernel: unable to use mex version of circ_corrcl; using native MATLAB version (slower).');
        [rho, pval] = hnf_circ_corrcl_vec(alpha_d, x_d);
    end
else
    [rho, pval] = hnf_circ_corrcl_vec(alpha_d, x_d);
end

end




