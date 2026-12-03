function EEG = hnf_ensure_event_fields(EEG)
% HNF_ENSURE_EVENT_FIELDS  Supply missing event, urevent and set-name fields required by EEGLAB epoching.
%
% Supply empty event containers when absent and normalize the set name before passing
% the dataset to the epoching provider.
if ~isfield(EEG, 'event')
    EEG.event = [];
end
if ~isfield(EEG, 'urevent')
    EEG.urevent = [];
end
if ~isfield(EEG, 'setname') || ...
        ~(ischar(EEG.setname) || ...
        (isstring(EEG.setname) && isscalar(EEG.setname))) || ...
        isempty(strtrim(char(EEG.setname)))
    EEG.setname = 'nf_dataset';
else
    EEG.setname = char(EEG.setname);
end
end
