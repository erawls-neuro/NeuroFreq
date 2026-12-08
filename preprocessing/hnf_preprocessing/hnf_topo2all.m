function chanlocs = hnf_topo2all(chanlocs, varargin)
% Convert EEGLAB polar geometry using its standard head radius when unknown.
% eeg_checkset can add an empty sph_radius field to every channel.
% EEGLAB 2026.1 then computes mean([]), creating all-NaN X/Y/Z. Removing
% only the wholly empty field selects EEGLAB's defined 85 mm default.
% The top-level default is 'arithmetic','standard'. Pass 'arithmetic','robust' to opt in for this call and its helpers.

[~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
if isfield(chanlocs,'sph_radius') && all(cellfun(@isempty,{chanlocs.sph_radius}))
    chanlocs = rmfield(chanlocs,'sph_radius');
end
chanlocs = convertlocs(chanlocs,'topo2all');
end
