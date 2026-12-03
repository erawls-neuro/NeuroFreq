function [EEG, decomposition] = hnf_detach_ica_for_epoching(EEG)
% HNF_DETACH_ICA_FOR_EPOCHING  Save fitted ICA fields before calling an epoching routine that could reshape or overwrite them.
%
% The separate decomposition carries the weights, sphere, inverse maps, training
% channel indices and component rejection mask. Epoch-specific activation samples are
% discarded.
fieldNames = { ...
    'icaweights', ...
    'icasphere', ...
    'icawinv', ...
    'icachansind'};
decomposition = struct();
decomposition.gcompreject = [];

if isfield(EEG, 'reject') && isstruct(EEG.reject) && ...
        isfield(EEG.reject, 'gcompreject')
    decomposition.gcompreject = EEG.reject.gcompreject;
end

for fieldIndex = 1:numel(fieldNames)
    fieldName = fieldNames{fieldIndex};

    if isfield(EEG, fieldName)
        decomposition.(fieldName) = EEG.(fieldName);
        EEG.(fieldName) = [];
    else
        decomposition.(fieldName) = [];
    end
end

if isfield(EEG, 'icaact')
    EEG.icaact = [];
end
end
