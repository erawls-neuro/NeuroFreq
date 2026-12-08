function [labels, details] = hnf_ica_protected_channels(options, sourceMontage, targetMontage)
% HNF_ICA_PROTECTED_CHANNELS  Resolve rank-repair constraints to electrode labels.
% Numeric inputs refer to the selected raw-input montage, before bad-channel
% handling. Rank protection applies to rank repair and does not override an
% earlier artifact-channel rejection. A required channel already removed
% upstream raises its actionable diagnostic before ICA fitting starts.
%
% Active epoch detectors can require explicit channelIndices or
% localChannelIndices. Preserve those channels during rank repair so the
% same detector request remains usable after ICA. ignoredChannels does not
% require retaining an electrode.
sourceLabels = {sourceMontage.labels};
targetLabels = {targetMontage.labels};
requested = {};
origins = {};
if isfield(options, 'rankProtectedChannels')
    value = resolve(options.rankProtectedChannels, sourceLabels, 'rankProtectedChannels');
    requested = [requested value];
    origins = [origins repmat({'rankProtectedChannels'}, 1, numel(value))];
end
optionNames = {'amplitudeOptions','fftOptions','peakToPeakOptions', ...
    'stepOptions','gradientOptions','flatlineOptions','clippingOptions', ...
    'fasterEpochOptions','eeglabEpochOptions','jointProbabilityOptions'};
detectorNames = {'threshold','fft','peak2peak','step','gradient', ...
    'flatline','clipping','faster','eeglabstats','jointprobability'};
channelFields = {'channelIndices','localChannelIndices'};
for k = 1:numel(optionNames)
    if ~isfield(options, 'epochDetectors') || ...
            ~any(strcmp(options.epochDetectors, detectorNames{k})) || ...
            ~isfield(options, optionNames{k})
        continue
    end
    settings = options.(optionNames{k});
    for f = 1:numel(channelFields)
        name = channelFields{f};
        if ~isfield(settings, name), continue; end
        origin = [optionNames{k} '.' name];
        value = resolve(settings.(name), sourceLabels, origin);
        requested = [requested value]; %#ok<AGROW>
        origins = [origins repmat({origin}, 1, numel(value))]; %#ok<AGROW>
    end
end
[present, targetIndices] = ismember(hnf_lower_labels(requested), ...
    hnf_lower_labels(targetLabels));
if any(~present)
    first=find(~present,1);
    if strcmp(origins{first},'rankProtectedChannels')
        identifier='nf_preprocess:RankProtectedChannelUnavailable';
    else
        identifier='nf_preprocess:EpochChannelUnavailable';
    end
    error(identifier, ...
        ['%s requires channel %s, which earlier channel handling or precleaning ' ...
        'removed. Rank protection cannot restore an artifact-rejected channel. ' ...
        'Review that earlier decision or revise the explicit required-channel ' ...
        'request before ICA fitting.'],origins{first},requested{first});
end
indices = unique(targetIndices(present), 'stable');
labels = targetLabels(indices);
details = struct('source','selected raw-input montage', ...
    'target','pre-ICA working montage','requestedLabels',{requested}, ...
    'requestSources',{origins},'retainedLabels',{labels}, ...
    'unavailableBeforeICA',{requested(~present)});
end

function labels = resolve(value, sourceLabels, origin)
% Normalize one explicit request without changing channel identity or order.
if isempty(value), labels = {}; return; end
isDetector = ~strcmp(origin, 'rankProtectedChannels');
identifier = 'nf_preprocess:InvalidRankProtectedChannels';
if isDetector, identifier = 'nf_preprocess:InvalidEpochChannelIndices'; end
if isnumeric(value)
    if ~isreal(value) || ~isvector(value) || any(~isfinite(value)) || ...
            any(value ~= round(value)) || any(value < 1) || ...
            any(value > numel(sourceLabels)) || numel(unique(value)) ~= numel(value)
        error(identifier, ...
            '%s must contain unique indices into the selected raw-input montage.', origin);
    end
    labels = sourceLabels(reshape(double(value), 1, []));
    return
end
if isDetector
    error(identifier, ...
        '%s must contain unique indices into the selected raw-input montage.', origin);
end
if ischar(value), value = {value};
elseif isstring(value), value = cellstr(value(:)); end
if ~iscellstr(value)
    error(identifier, ...
        '%s must contain channel labels or numeric channel indices.', origin);
end
value = reshape(value, 1, []);
[present, indices] = ismember(hnf_lower_labels(value), hnf_lower_labels(sourceLabels));
if any(~present) || numel(unique(indices)) ~= numel(indices)
    error(identifier, ...
        '%s must name unique channels in the selected raw-input montage.', origin);
end
labels = sourceLabels(indices);
end
