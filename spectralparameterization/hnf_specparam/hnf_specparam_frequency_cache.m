function cache = hnf_specparam_frequency_cache(freqs, varargin)
% HNF_SPECPARAM_FREQUENCY_CACHE Cache invariants for a repeated frequency grid.
%
% Require at least two strictly increasing positive frequencies in Hz. Cache
% the natural/log10 grids and the centered fixed-model predictor and its sum
% of squares. Reuse only for the same grid.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
end
persistent cachedFreqs
persistent cachedValues

validateattributes(freqs, {'numeric'}, {'vector','real','finite','positive'});
freqRow = double(freqs(:).');
if numel(freqRow) < 2 || any(diff(freqRow) <= 0)
    error('NeuroFreq:FrequencyGrid', ...
        'Spectral parameterization requires at least two strictly increasing positive frequencies.');
end

if ~isempty(cachedFreqs)
    if isequal(freqRow, cachedFreqs)
        cache = cachedValues;
        return
    end
end

cache = struct();
cache.freqs = freqRow;
cache.log10Freqs = log10(freqRow);
cache.logFreqs = log(freqRow);
cache.fixedPredictor = -cache.log10Freqs(:);
cache.fixedPredictorMean = mean(cache.fixedPredictor);
cache.fixedPredictorCentered = ...
    cache.fixedPredictor - cache.fixedPredictorMean;
cache.fixedPredictorSumSquares = sum( ...
    cache.fixedPredictorCentered .* cache.fixedPredictorCentered);

if numel(freqRow) > 1
    cache.frequencyResolution = mode(diff(freqRow));
else
    cache.frequencyResolution = NaN;
end

cachedFreqs = freqRow;
cachedValues = cache;

end
