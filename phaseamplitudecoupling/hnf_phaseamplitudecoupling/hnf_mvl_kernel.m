function mvl = hnf_mvl_kernel(phas, pow, varargin)
% HNF_MVL_KERNEL  Select the native or interpreted mean-vector-length evaluator.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'standard'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,1); %#ok<NASGU>
use_mex = args{1};
if inputCount < 3 || isempty(use_mex)
    use_mex = true;
end

phas_d = double(phas);
pow_d  = double(pow);

if use_mex && hnf_arithmetic_enabled() && hnf_mex_available('hnf_mvl_mex')
    try
        mvl = hnf_mvl_mex(phas_d, pow_d);
    catch failure
        if ~hnf_mex_load_error(failure), rethrow(failure); end
        warning('mvl_kernel: unable to use mex version of MVL; using native MATLAB version (slower).');
        mvl = hnf_mvl_vec(phas_d, pow_d);
    end
else
    mvl = hnf_mvl_vec(phas_d, pow_d);
end

end






