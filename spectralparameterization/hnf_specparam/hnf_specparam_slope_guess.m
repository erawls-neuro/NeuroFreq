function guess = hnf_specparam_slope_guess(freqs, spectrum, varargin)
% Endpoint slope in log10-Hz. Take a log difference for very wide grids
% and log1p for adjacent frequencies whose separately rounded logs coincide.
%
% Return the initial 1/f exponent from the decrease in log10 power divided
% by the number of decades between the endpoint frequencies. Intermediate
% frequencies do not enter this initial guess.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,0); %#ok<NASGU>
end
lo = double(freqs(1));
hi = double(freqs(end));
if ~hnf_arithmetic_enabled()
    guess = (double(spectrum(1))-double(spectrum(end)))/log10(hi/lo);
    return
end
if hi-lo <= lo
    decades = log1p((hi-lo)/lo)/log(10);
else
    decades = log10(hi)-log10(lo);
end
first = double(spectrum(1)); last = double(spectrum(end));
change = first-last;
if isinf(change) && isfinite(first) && isfinite(last)
    guess = (first/2-last/2)/(decades/2);
else
    guess = change/decades;
end
end
