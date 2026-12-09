function parm_spec = nf_specparam(spec, freqs, varargin)
% NF_SPECPARAM Parameterize one log10 power spectrum.
%
% parm_spec = nf_specparam(spec, freqs, Name, Value, ...)
%
% This MATLAB implementation was adapted from the implementation for
% Brainstorm. If used, please retain the citations below.
%
% This is the validating entry point. The numerical work is delegated
% to specparam_fit so repeated calls can bypass inputParser after their
% options have been validated once.
%
% INPUTS
% ------
% spec  : F-element row or column log10 power spectrum.
% freqs : F-element row or column frequency vector in Hz.
%
% NAME-VALUE OPTIONS
% ------------------
% peakWidthLims : [minimum maximum] peak bandwidth in Hz. Default [0.5 12].
% maxPeaks      : Maximum number of candidate peaks. Default numel(freqs).
% minPeakHeight : Minimum candidate peak height. Default 0.
% aPeriodicMode : 'fixed' or 'knee'. Default 'fixed'.
%   'apRegression' : 'ols' (default) uses the original lower-envelope
%                    initialization for peak searches and least-squares
%                    background refitting in log10 power. 'bisquare' uses
%                    Tukey's bisquare for both background fits on all bins.
%                    The peak objective stays the same. Bisquare requires
%                    more bins than background coefficients (fixed 2, knee 3)
%                    and works with either 'arithmetic' mode.
% peakThreshold : Candidate threshold in residual standard deviations.
% threshAfter   : Apply intended post-fit limits for unconstrained fits.
% peakType      : Gaussian (width parameter = SD) or Cauchy (HWHM).
% optim         : Enable constrained peak fitting (default 1). MATLAB uses
%                 fmincon when available. Octave uses optim fmincon or core sqp.
% ag            : Initial aperiodic-exponent guess.
%
% REFERENCES
% ----------
% Wilson, L. E., da Silva Castanheira, J., and Baillet, S. (2022).
% Time-resolved parameterization of aperiodic and periodic brain activity.
% eLife, 11, e77348.
%
% Donoghue, T. et al. (2020). Parameterizing neural power spectra into
% periodic and aperiodic components. Nature Neuroscience, 23, 1655-1665.
%
% Tadel, F., Baillet, S., Mosher, J. C., Pantazis, D., and Leahy, R. M.
% (2011). Brainstorm: A user-friendly application for MEG/EEG analysis.
% Computational Intelligence and Neuroscience, 2011, 879716.
% https://doi.org/10.1155/2011/879716
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'standard'.

[varargin, arithmeticGuard] = hnf_arithmetic_scope(varargin); %#ok<NASGU>
p = inputParser;

validBinary = @(x) isscalar(x) && (x == 0 || x == 1);
validScalar = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
validWidths = @(x) isnumeric(x) && isreal(x) && numel(x) == 2 && ...
    all(isfinite(x(:))) && x(1) > 0 && x(2) >= x(1);
expectedAperiodicMode = @(x) any(validatestring(x, {'knee', 'fixed'}));

defaultPeakWidthLimits = [0.5 12];
defaultMaxPeaks = numel(freqs);
defaultMinPeakHeight = 0;
defaultAperiodicMode = 'fixed';
defaultPeakThreshold = 2.0;
defaultThresholdAfter = 1;
defaultOptimization = 1;
validateattributes(spec, {'numeric'}, {'vector','real','finite','nonempty'});
hnf_specparam_frequency_cache(freqs); % Validate the frequency grid before taking logs.
if numel(freqs) ~= numel(spec)
    error('nf_specparam:SizeMismatch','spec and freqs must have the same length.');
end
defaultAperiodicGuess = hnf_specparam_slope_guess(freqs,spec);

addRequired(p, 'spec');
addRequired(p, 'f');
addParameter(p, 'peakWidthLims', defaultPeakWidthLimits, validWidths);
addParameter(p, 'maxPeaks', defaultMaxPeaks, @(x) validScalar(x) && x >= 0 && x == fix(x));
addParameter(p, 'minPeakHeight', defaultMinPeakHeight, @(x) validScalar(x) && x >= 0);
addParameter(p, 'aPeriodicMode', defaultAperiodicMode, expectedAperiodicMode);
addParameter(p, 'apRegression', 'ols', @(x) any(validatestring(x, {'ols','bisquare'})));
addParameter(p, 'peakThreshold', defaultPeakThreshold, @(x) validScalar(x) && x >= 0);
addParameter(p, 'threshAfter', defaultThresholdAfter, validBinary);
addParameter(p, 'optim', defaultOptimization, validBinary);
addParameter(p, 'peakType', 'gaussian', @(x) any(validatestring(x, {'gaussian','cauchy'})));
addParameter(p, 'ag', defaultAperiodicGuess, validScalar);

parse(p, spec, freqs, varargin{:});

options = p.Results;
options.aPeriodicMode = validatestring(options.aPeriodicMode, {'fixed','knee'});
options.apRegression = validatestring(options.apRegression, {'ols','bisquare'});
options.peakType = validatestring(options.peakType, {'gaussian','cauchy'});
if strcmp(options.aPeriodicMode,'knee') && numel(freqs) < 3
    error('nf_specparam:TooFewFrequencies','A three-parameter knee fit needs at least three frequencies.');
end
parm_spec = hnf_specparam_fit(spec, freqs, options);

end
