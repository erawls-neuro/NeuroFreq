function err = hnf_error_model(params, xVals, yVals, guess, guessWeight, varargin)
% HNF_ERROR_MODEL Peak-model SSE with optional initial-guess penalties.
%
% Reshape packed candidate parameters into center, height and width columns,
% then compare their sum to the flattened log10 spectrum. Optional
% weak/strong penalties use deviations in center and height from the initial
% guesses.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,5,1); %#ok<NASGU>
peakType = args{1};
if inputCount < 6, peakType = 'gaussian'; end
params = reshape(params, [], 3);
fittedVals = hnf_specparam_peak_model(xVals, params, peakType);
residual = yVals(:).' - fittedVals;


weakWeight = 1e2;
strongWeight = 1e7;

if strcmp(guessWeight, 'weak')
    penaltyWeight = weakWeight;
elseif strcmp(guessWeight, 'strong')
    penaltyWeight = strongWeight;
else
    penaltyWeight = 0;
end

differences = [];
if penaltyWeight > 0
    differences = params(:,1:2) - guess(:,1:2);
end
err = hnf_specparam_sse(residual,differences,penaltyWeight);

end
