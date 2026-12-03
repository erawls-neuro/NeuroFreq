function EEG = hnf_clear_eeg_behavior(EEG)
% HNF_CLEAR_EEG_BEHAVIOR  Remove both behavioral metadata aliases before processing a dataset with a changed trial index.
%
% Clear the behav and behavior aliases in EEG.etc together so a stale trial assignment
% cannot survive via the alternative spelling.
if ~isfield(EEG, 'etc') || ~isstruct(EEG.etc)
    return
end
fields = {'behav', 'behavior'};
for fieldIndex = 1:numel(fields)
    if isfield(EEG.etc, fields{fieldIndex})
        EEG.etc = rmfield(EEG.etc, fields{fieldIndex});
    end
end
end
