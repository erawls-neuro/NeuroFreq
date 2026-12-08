function loss = hnf_knee_loss(freqs, powerSpectrum, logFreqs, initial, cache, varargin)
% Choose the objective once per fit so each simplex evaluation does only
% the spectral math. The returned callback retains the selected arithmetic.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'standard'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,5,0); %#ok<NASGU>
end
approved = ~isfield(cache,'approvedKneeKernel') || ...
    (~isempty(cache.approvedKneeKernel) && strcmp(which('hnf_knee_loss_mex'),cache.approvedKneeKernel));
if hnf_arithmetic_enabled() && approved && exist('hnf_mex_available','file')==2 && hnf_mex_available('hnf_knee_loss_mex')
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
