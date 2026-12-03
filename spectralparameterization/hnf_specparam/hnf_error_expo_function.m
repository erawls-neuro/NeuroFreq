function err = hnf_error_expo_function(params, xs, ys, varargin)
% HNF_ERROR_EXPO_FUNCTION  Return the squared residual loss for a knee aperiodic model.
%
% params is [offset,knee,exponent], xs is in Hz, ys is observed log10 power.
% An optional natural-log frequency cache avoids repeating log(xs) during
% optimization. The returned loss is a scalar SSE.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,3,1); %#ok<NASGU>
logXs = args{1};
if inputCount < 4
    logXs = log(xs);
end

model = hnf_expo_function(xs, params, logXs);
residual = ys(:) - model(:);
err = hnf_specparam_sse(residual,[],0);

end
