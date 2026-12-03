function EEG = hnf_restore_ica_after_epoching(EEG, decomposition)
% HNF_RESTORE_ICA_AFTER_EPOCHING  Restore the saved ICA weights and channel indices after epoch selection, discarding cached activations.
%
% Reattach the saved channel mapping and decomposition fields after epoching.
% Component activations can be recalculated on the newly epoched samples.
fieldNames = { ...
    'icaweights', ...
    'icasphere', ...
    'icawinv', ...
    'icachansind'};

for fieldIndex = 1:numel(fieldNames)
    fieldName = fieldNames{fieldIndex};
    EEG.(fieldName) = decomposition.(fieldName);
end

EEG.icaact = [];

componentCount = size(decomposition.icaweights, 1);

if componentCount > 0
    if ~isfield(EEG, 'reject') || ~isstruct(EEG.reject)
        EEG.reject = struct();
    end

    if numel(decomposition.gcompreject) == componentCount
        EEG.reject.gcompreject = reshape( ...
            logical(decomposition.gcompreject), ...
            1, ...
            componentCount);
    else
        EEG.reject.gcompreject = false(1, componentCount);
    end
elseif isfield(EEG, 'reject') && isstruct(EEG.reject)
    EEG.reject.gcompreject = [];
end

if isfield(EEG, 'chaninfo') && isstruct(EEG.chaninfo)
    EEG.chaninfo.icachansind = decomposition.icachansind;
end
end
