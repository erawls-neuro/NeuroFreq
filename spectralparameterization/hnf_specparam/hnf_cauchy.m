function values = hnf_cauchy(freqs, center, height, halfWidth, varargin)
% HNF_CAUCHY  Lorentzian peak of a given height and half-width at half-height.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'standard'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,4,0); %#ok<NASGU>
end
values = hnf_peak_values(freqs,center,height,halfWidth,'cauchy');
end
