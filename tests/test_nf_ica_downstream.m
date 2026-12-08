function test_nf_ica_downstream()
% TEST_NF_ICA_DOWNSTREAM  Preserve channel identity and rectangular-ICA QC.
% These fixtures exercise the preprocessing protection helper directly and
% the public quality entry point. The synthetic ICA model has four sensors,
% two components and a separate sensor residual outside the modeled space.
root = fileparts(fileparts(mfilename('fullpath')));
savedPath = path;
restore = onCleanup(@() path(savedPath)); %#ok<NASGU>
addpath(fullfile(root,'preprocessing'), ...
    fullfile(root,'preprocessing','hnf_preprocessing'), ...
    fullfile(root,'helpers','octavecompat'), ...
    fullfile(root,'helpers','robustarithmetic'));
source = struct('labels', {'Fp1','Fz','C3','C4'});
target = source([4 1 3]);
options = struct('rankProtectedChannels',3,'epochDetectors',{{'fft'}}, ...
    'fftOptions',struct('channelIndices',[1 4],'localChannelIndices',3, ...
    'ignoredChannels',3),'amplitudeOptions',struct('channelIndices',99));
[labels, details] = hnf_ica_protected_channels(options, source, target);
assert(isequal(labels, {'C3','Fp1','C4'}));
assert(isempty(details.unavailableBeforeICA));
assert(~any(strcmp(details.requestSources, 'fftOptions.ignoredChannels')));
options.fftOptions.localChannelIndices=2;
expect_error(@() hnf_ica_protected_channels(options,source,target), ...
    'nf_preprocess:EpochChannelUnavailable');
options.fftOptions.localChannelIndices=3;
options.rankProtectedChannels=2;
expect_error(@() hnf_ica_protected_channels(options,source,target), ...
    'nf_preprocess:RankProtectedChannelUnavailable');
options.rankProtectedChannels = {'c4','fp1'};
options.epochDetectors = {'none'};
[labels, details] = hnf_ica_protected_channels(options, source, target);
assert(isequal(labels, {'C4','Fp1'}) && isempty(details.unavailableBeforeICA));
options.rankProtectedChannels = {'Fp1','fp1'};
expect_error(@() hnf_ica_protected_channels(options,source,target), ...
    'nf_preprocess:InvalidRankProtectedChannels');
options.rankProtectedChannels = [];
options.epochDetectors = {'fft'};
options.fftOptions.channelIndices = [1 5];
expect_error(@() hnf_ica_protected_channels(options,source,target), ...
    'nf_preprocess:InvalidEpochChannelIndices');

time = (0:511)/128;
data = [sin(2*pi*8*time);cos(2*pi*13*time); ...
    sin(2*pi*19*time);cos(2*pi*23*time)];
eeg = struct('data',data,'nbchan',4,'pnts',512,'trials',1, ...
    'srate',128,'xmin',0,'xmax',511/128,'chanlocs',source);
model = eeg;
model.icachansind = 1:4;
model.icaweights = [1 0 0 0;0 1 0 0];
model.icasphere = eye(4);
model.icawinv = model.icaweights';
cleaned = eeg;
cleaned.data(1,:) = 0;
components = struct('nComponents',2,'rejected',1,'nRejected',1, ...
    'nRetained',1);
ica = struct('method','iclabel','algorithm','runica','applied',true, ...
    'status','applied','reason','','rank',struct('afterRepair',2), ...
    'components',components);
ica.classification = struct('classNames',{{'Brain','Muscle','Eye', ...
    'Heart','Line noise','Channel noise','Other'}}, ...
    'probabilities',[0 0 1 0 0 0 0;1 0 0 0 0 0 0]);
report = struct('ica',ica,'steps',struct('ica',struct('applied',true)));
for arithmetic = {'robust','standard'}
    quality = nf_eegquality(eeg,cleaned,'report',report,'icaModel',model, ...
        'plot',false,'arithmetic',arithmetic{1});
    impact = quality.metrics.icaSpatialImpact;
    assert(impact.available && impact.nChannels==4 && impact.nComponents==2);
    assert(strcmp(impact.decompositionShape,'rectangular'));
    expected = [sqrt(mean(data(1,:).^2));0;0;0];
    assert(max(abs(impact.totalRejectedRmsMicrovolts(:)-expected))<1e-12);
    assert(quality.actions.ica.applied && quality.actions.ica.nComponents==2);
    assert(quality.actions.ica.nRetained==1 && quality.actions.ica.rank==2);
end

% A failed rank plan retains usable EEG, but it cannot create a zero-effect
% successful-ICA report merely because the pre-subtraction model is empty.
reason = 'No eligible channel subset passed the ICA rank criterion.';
report.ica.applied = false;
report.ica.status = 'not-applied-rank';
report.ica.reason = reason;
report.ica.components = struct('nComponents',0,'rejected',[], ...
    'nRejected',0,'nRetained',0);
report.steps.ica = struct('applied',false,'reason',reason);
quality = nf_eegquality(eeg,eeg,'report',report,'icaModel',[],'plot',false);
assert(~quality.metrics.icaSpatialImpact.available);
assert(strcmp(quality.metrics.icaSpatialImpact.reason,reason));
assert(~quality.actions.ica.available && ~quality.actions.ica.applied);
assert(quality.actions.ica.requiresReview && quality.actions.ica.nComponents==0);
assert(any(strcmp({quality.alerts.items.code},'ica_not_applied')));
fprintf('PASS protected channel identities, rectangular ICA QC and explicit unapplied-stage reporting.\n');
end

function expect_error(call, identifier)
% Confirm invalid explicit channel requests preserve a useful public error.
caught = false;
try, call(); catch problem, caught = strcmp(problem.identifier,identifier); end
assert(caught);
end
