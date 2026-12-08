function mi = hnf_mi_kernel(phas, pow, nbin, varargin)
% HNF_MI_KERNEL  Select the native or interpreted modulation-index evaluator.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'standard'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,3,1); %#ok<NASGU>
use_mex = args{1};
if inputCount < 4 || isempty(use_mex)
    use_mex = true;
end

phas_d = double(phas);
pow_d  = double(pow);

if use_mex && hnf_arithmetic_enabled() && hnf_mex_available('hnf_mi_mex')
    try
        mi = hnf_mi_mex(phas_d, pow_d, nbin);
    catch failure
        if ~hnf_mex_load_error(failure), rethrow(failure); end
        warning('mi_kernel: unable to use mex version of MI; using native MATLAB version (slower).');
        mi = hnf_mi_vec(phas_d, pow_d, nbin);
    end
else
    mi = hnf_mi_vec(phas_d, pow_d, nbin);
end

end





