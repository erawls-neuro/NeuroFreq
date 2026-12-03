function aperiodicParams = hnf_simple_ap_fit(freqs, powerSpectrum, aperiodicMode, varargin)
% SIMPLE_AP_FIT Fit the aperiodic component of a log10 power spectrum.
%
% The fixed model returns [offset,exponent] and the knee model returns
% [offset,knee,exponent]. The optional initial exponent and matching
% frequency cache may be reused across spectra.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,3,2); %#ok<NASGU>
[aperiodicGuess, frequencyCache] = args{:};
freqs = double(freqs(:).');
powerSpectrum = double(powerSpectrum(:).');
if inputCount < 4 || isempty(aperiodicGuess)
    aperiodicGuess = hnf_specparam_slope_guess(freqs,powerSpectrum);
end

if inputCount < 5 || isempty(frequencyCache)
    frequencyCache = hnf_specparam_frequency_cache(freqs);
end

switch aperiodicMode
    case 'fixed'
        [aperiodicParams, fullRank] = hnf_specparam_fixed_ap_fit( ...
            frequencyCache.log10Freqs, powerSpectrum, frequencyCache);

        if fullRank == false
            searchOptions = hnf_ap_search_options();
            guessVector = [powerSpectrum(1) aperiodicGuess];
            loss = @(p) hnf_error_expo_nk_function(p,freqs,powerSpectrum,frequencyCache.log10Freqs);
            aperiodicParams = fminsearch(loss,guessVector,searchOptions);
        end

    case 'knee'
        searchOptions = hnf_ap_search_options();
        guessVector = [powerSpectrum(1) 0 aperiodicGuess];
        loss = hnf_knee_loss(freqs,powerSpectrum,frequencyCache.logFreqs,guessVector,frequencyCache);
        aperiodicParams = fminsearch(loss,guessVector,searchOptions);
end

end
