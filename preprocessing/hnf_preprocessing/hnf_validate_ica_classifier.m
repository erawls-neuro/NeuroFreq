function hnf_validate_ica_classifier(method,rankDeficiency,caller)
% HNF_VALIDATE_ICA_CLASSIFIER  Reject incompatible explicit ICA choices early.
% HNF_VALIDATE_ICA_CLASSIFIER(METHOD,RANKDEFICIENCY,CALLER) validates the
% canonical classifier name against the requested rank policy. CALLER names
% the public entry point, such as nf_cleanic or nf_preprocess, for its error
% identifier. Invoke this after option normalization and before EEG changes,
% preprocessing, dependency checks, or ICA fitting.
%
% Released ADJUST and MADE adjusted_ADJUST contain electrode/component
% dimension assumptions. NF therefore requires rankDeficiency='channels'
% whenever either official classifier is selected. The incompatible 'pca'
% policy is rejected even when a particular recording might later prove
% full rank. No vendor source, feature formula, or method choice is adapted.
%
% Explicit nfadjust and nfadjustedadjust select NeuroFreq implementations;
% they are distinct methods and may produce different component decisions.
% FASTER, MARA and ICLabel are not excluded by this policy. Their installed
% provider APIs and dependencies retain their separate preflight checks;
% accepting a combination here is not scientific or runtime validation.
if nargin<3 || isempty(caller), caller='NeuroFreq'; end
if strcmp(rankDeficiency,'pca') && ...
        any(strcmp(method,{'adjust','adjustedadjust'}))
    if strcmp(method,'adjust')
        provider='official ADJUST'; native='nfadjust';
    else
        provider='official MADE adjusted_ADJUST'; native='nfadjustedadjust';
    end
    error([caller ':IncompatibleRankClassifier'], ...
        ['rankDeficiency=''pca'' is incompatible with %s because its released ' ...
         'implementation assumes equal electrode and component counts. ' ...
         'Use rankDeficiency=''channels'' to preserve the selected published ' ...
         'classifier, or explicitly select ''%s'', a different NeuroFreq ' ...
         'implementation. NF does not change classifiers or adapt vendor code.'], ...
        provider,native);
end
end
