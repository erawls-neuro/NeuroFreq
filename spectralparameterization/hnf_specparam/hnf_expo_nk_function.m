function ys = hnf_expo_nk_function(freqs, params, varargin)
%       Exponential function to use for fitting 1/f, without a 'knee'.
%
%       Parameters
%       ----------
%       freqs : 1xn array
%           Input x-axis values.
%       params : 1x2 array (offset, exp)
%           Parameters (offset, exp) that define Lorentzian function:
%           ys = offset - exponent*log10(freqs)
%
%       Returns
%       -------
%       ys :    1xn array
%           Output values for exponential (no-knee) function.
%
% freqs is positive Hz and params is [offset,exponent]. Return offset -
% exponent*log10(freqs) in log10-power units and with the same shape as the
% frequency array.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,0); %#ok<NASGU>
end
    ys = params(1) - params(2) .* log10(freqs);

end
