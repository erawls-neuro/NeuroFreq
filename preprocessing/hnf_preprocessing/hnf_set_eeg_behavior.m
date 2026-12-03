function EEG = hnf_set_eeg_behavior(EEG, behavior)
% HNF_SET_EEG_BEHAVIOR  Write the same trial-aligned metadata to EEG.etc.behav and the compatibility field EEG.etc.behavior.
%
% Store the same behavior object under both supported EEG.etc names for subsequent
% behavior-to-epoch alignment.
if ~isfield(EEG, 'etc') || isempty(EEG.etc)
    EEG.etc = struct();
end
behavior = reshape(behavior, 1, []);
EEG.etc.behav = behavior;
EEG.etc.behavior = behavior;
end
