function err = hnf_error_expo_nk_function(params, xs, ys, varargin)
% HNF_ERROR_EXPO_NK_FUNCTION  Return the squared residual loss for a fixed aperiodic model.
%
% params is [offset,exponent]. xs is in Hz, ys contains matched log10 powers
% and the optional cache is log10(xs). Sum squares over all observed
% frequency bins.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,3,1); %#ok<NASGU>
log10Xs = args{1};
if inputCount < 4
    log10Xs = log10(xs);
end

model = params(1) - params(2) .* log10Xs;
residual = ys(:) - model(:);
err = hnf_specparam_sse(residual,[],0);

end
