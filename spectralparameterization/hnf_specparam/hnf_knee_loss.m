function loss = hnf_knee_loss(freqs, powerSpectrum, logFreqs, initial, cache, varargin)
% Choose the objective once per fit so each simplex evaluation does only
% the spectral math. The returned callback retains the selected arithmetic.
%
% Inputs include positive Hz, observed log10 power, the corresponding
% natural-log frequency grid and a three-parameter initial guess. Return a
% function handle accepting [offset,knee,exponent] and yielding scalar SSE.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,5,0); %#ok<NASGU>
end
if isfield(cache,'approvedKneeKernel')
    nativeAvailable = hnf_mex_available('hnf_knee_loss_mex',cache.approvedKneeKernel);
else
    nativeAvailable = hnf_mex_available('hnf_knee_loss_mex');
end
if hnf_arithmetic_enabled() && nativeAvailable
    try
        probe = hnf_knee_loss_mex(initial,logFreqs,powerSpectrum); %#ok<NASGU>
        loss = @(p) hnf_knee_loss_mex(p,logFreqs,powerSpectrum);
        return
    catch err
        if ~hnf_mex_load_error(err), rethrow(err); end
    end
end
arithmetic = hnf_arithmetic_name(hnf_arithmetic_enabled());
loss = @(p) hnf_error_expo_function(p,freqs,powerSpectrum,logFreqs, ...
    'arithmetic',arithmetic);
end
