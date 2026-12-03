function b = hnf_stats_restore_beta(b,yScale,xScale, varargin)
% Back-transform coefficient rows (predictors) and columns (outcomes) to
% physical units using the fitting scales. In robust mode scales are exact
% powers of two.
% Restore beta in measurement/predictor units. The quotient of scale factors
% alone can overflow even when the coefficient is representable.
[varargin, arithmeticGuard, useRobust] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
if ~isempty(varargin), error('NeuroFreq:UnknownOption','Unexpected trailing arguments.'); end
if ~useRobust
    b = (b .* yScale) ./ xScale(:);
    return
end
[fraction,be] = log2(b);
[~,ye] = log2(yScale);
[~,xe] = log2(xScale(:));
b = pow2(fraction,be + ye - xe);
end
