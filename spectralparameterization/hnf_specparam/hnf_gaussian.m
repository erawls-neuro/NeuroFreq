function ys = hnf_gaussian(freqs, mu, hgt, sigma, varargin)
%       Gaussian function to use for fitting.
%
%       Parameters
%       ----------
%       freqs : 1xn array
%           Frequency vector to create gaussian fit for.
%       mu, hgt, sigma : doubles
%           Parameters that define gaussian function (centre frequency,
%           height, and standard deviation).
%
%       Returns
%       -------
%       ys :    1xn array
%       Output values for gaussian function.
%
% mu and sigma are in Hz. At mu the curve reaches hgt, in the same
% log10-power units as the flattened spectrum. Gaussian sigma is distinct
% from full width at half maximum.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,4,0); %#ok<NASGU>
end
ys = hnf_peak_values(freqs,mu,hgt,sigma,'gaussian');
end
