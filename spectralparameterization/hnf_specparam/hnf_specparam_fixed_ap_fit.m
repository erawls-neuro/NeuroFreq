function [aperiodicParams, fullRank] = hnf_specparam_fixed_ap_fit(log10Freqs, powerSpectrum, varargin)
% HNF_SPECPARAM_FIXED_AP_FIT Exact least-squares fixed aperiodic fit.
%
% The fixed model is y = offset - exponent * log10(f). Its two parameters
% therefore have an exact linear least-squares solution.
%
% Pass log10 frequencies and matching log10 power. fullRank reports whether
% a slope is identifiable. The caller can retain its original numerical
% search when the predictor has insufficient spread.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,1); %#ok<NASGU>
frequencyCache = args{1};
response = double(powerSpectrum(:));

fullRank = false;
aperiodicParams = [NaN NaN];

if numel(log10Freqs) < 2
    return
end

if inputCount >= 3 && ~isempty(frequencyCache)
    predictor = frequencyCache.fixedPredictor;
    predictorMean = frequencyCache.fixedPredictorMean;
    predictorCentered = frequencyCache.fixedPredictorCentered;
    predictorSumSquares = frequencyCache.fixedPredictorSumSquares;
else
    predictor = -double(log10Freqs(:));
    predictorMean = mean(predictor);
    predictorCentered = predictor - predictorMean;
    predictorSumSquares = sum(predictorCentered .* predictorCentered);
end

if any(~isfinite(predictor)) || any(~isfinite(response))
    return
end

% Only exceptional magnitudes require rescaling. OLS commutes with
% scalar rescaling of y. Normalize before centering to protect its sums.
scale = max(abs(response));
if hnf_arithmetic_enabled() && (scale > 1e75 || (scale > 0 && scale < 1e-75))
    response = response/scale;
else
    scale = 1;
end
responseMean = mean(response);
responseCentered = response - responseMean;

if predictorSumSquares <= 0
    return
end

exponent = sum(predictorCentered .* responseCentered) ./ predictorSumSquares;
offset = responseMean - exponent .* predictorMean;

aperiodicParams = scale*[offset exponent];
fullRank = true;

end
