function method = hnf_adjust_backend(requested,announce)
% HNF_ADJUST_BACKEND  Preserve the caller's explicitly selected classifier.
% METHOD=HNF_ADJUST_BACKEND(REQUESTED,ANNOUNCE) returns REQUESTED unchanged.
% ANNOUNCE remains accepted for existing callers; it never suppresses a
% compatibility failure or changes the requested method.
%
% Released MADE adjusted_ADJUST dereferences MATLAB LinearModel diagnostics
% and uses MATLAB's findpeaks output contract. Octave's released statistics
% and signal APIs do not implement those contracts. Report this limitation
% explicitly. nfadjustedadjust is a separate NeuroFreq method that the user
% may select deliberately; it is not a substitute selected by this helper.
if nargin<2, announce=true; end %#ok<NASGU>
method = requested;
if exist('OCTAVE_VERSION','builtin') && strcmp(requested,'adjustedadjust')
    error('NeuroFreq:UnsupportedOctaveAdjustedADJUST', ...
        ['Official MADE adjusted_ADJUST requires MATLAB LinearModel residual ' ...
         'diagnostics and MATLAB findpeaks outputs that the released Octave ' ...
         'packages do not provide. Use MATLAB for this published classifier, ' ...
         'or explicitly select ''nfadjustedadjust'', a different NeuroFreq ' ...
         'implementation. NF does not substitute classifiers.']);
end
end
