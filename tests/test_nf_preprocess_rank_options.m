function test_nf_preprocess_rank_options()
% TEST_NF_PREPROCESS_RANK_OPTIONS  Keep rank policies and reports integrated.
% The production preprocessing stages run against controlled external
% providers, copied from the core ICA adapter fixture. Those providers do
% not estimate filters, artifact rules or ICA: they expose the channel and
% component counts passed across NF's real public stage boundaries.
root=fileparts(fileparts(mfilename('fullpath')));
savedPath=path; savedDirectory=pwd;
global NF_ICA_RANK_TEST
savedState=NF_ICA_RANK_TEST;
stage=tempname; mkdir(stage);
restore=onCleanup(@() finish(savedPath,savedDirectory,stage,savedState)); %#ok<NASGU>
addpath(root,fullfile(root,'preprocessing'), ...
    fullfile(root,'preprocessing','hnf_preprocessing'), ...
    fullfile(root,'helpers','octavecompat'), ...
    fullfile(root,'helpers','robustarithmetic'), ...
    fullfile(root,'setutilities','hnf_setutilities'));
for name={'pop_subcomp','pop_iclabel'}
    resolved=hnf_which_all(name{1});
    if ischar(resolved), resolved=cellstr(resolved); end
    for k=1:numel(resolved)
        directory=fileparts(resolved{k});
        if ~strncmp(directory,root,numel(root)) && ~isempty(strfind(path,directory)) %#ok<STREMP>
            rmpath(directory);
        end
    end
end
[providers,providerCleanup]=nf_test_ica_rank_providers(stage); %#ok<NASGU>
% Preflight always requires this entry point, although equal input/output
% rates must never call it. An unexpected call is an explicit test failure.
fid=fopen(fullfile(providers,'pop_resample.m'),'w');
assert(fid>=0);
fprintf(fid,['function EEG=pop_resample(varargin)\n' ...
    'error(''test_nf_preprocess_rank_options:UnexpectedResample'',''Equal rates must not resample.'');\nend\n']);
fclose(fid);
addpath(providers,'-begin'); cd(stage); rehash;

EEG=recording();
% Incompatible published classifiers are rejected before filtering or other
% providers can run, including aliases and otherwise full-rank inputs.
for method={'adjust','ADJUST','adjusted_ADJUST','made'}
    for preset={'BDC','MADE'}
        NF_ICA_RANK_TEST=state(EEG.data);
        caught=false;
        try
            nf_preprocess(EEG,'preset',preset{1},'icaMethod',method{1}, ...
                'rankDeficiency','pca');
        catch problem
            caught=strcmp(problem.identifier,'nf_preprocess:IncompatibleRankClassifier');
        end
        assert(caught && isempty(NF_ICA_RANK_TEST.fitCalls));
    end
end
for arithmetic={'robust','standard'}
    common={'channelMethod','none','precleanMethod','none', ...
        'icaMethod','iclabel','resample',128,'notch',0, ...
        'epochDetectors',{'peak2peak'}, ...
        'peakToPeakOptions',struct('channelIndices',6), ...
        'localInterp',false,'globalInterpolation',false, ...
        'rereference',false,'qualityCompute',true, ...
        'minimumSamplesPerRankSquared',1};
    for policy={'channels','pca'}
        NF_ICA_RANK_TEST=state(EEG.data);
        [out,report,quality]=nf_preprocess(EEG,'rankDeficiency',policy{1},common{:}, ...
            'arithmetic',arithmetic{1});
        assert(report.ica.applied && report.steps.ica.applied && ~report.requiresReview);
        assert(strcmp(report.steps.ica.rankDeficiency,policy{1}));
        assert(report.quality.computed && ~isfield(quality,'error'));
        assert(isequal(report.channels.icaRankProtection.retainedLabels,{'C6'}));
        assert(any(strcmp({out.chanlocs.labels},'C6')),'Required detector channel was removed by rank repair.');
        entries=report.epochs.channelOptionRemapping.entries;
        hits=find(cellfun(@(x) strcmp(x.option,'peakToPeakOptions') && ...
            strcmp(x.field,'channelIndices'),entries));
        assert(numel(hits)==1);
        entry=entries{hits};
        assert(isequal(entry.requestedLabels,{'C6'}));
        assert(strcmp(out.chanlocs(entry.resolvedIndices).labels,'C6'));
        assert(out.trials==8 && out.pnts==128 && isempty(out.icaweights));
        assert(report.ica.rank.afterRepair==3 && report.ica.components.nComponents==3);
        if strcmp(policy{1},'pca')
            assert(out.nbchan==6 && NF_ICA_RANK_TEST.fitCalls{1}.nChannels==6);
            assert(strcmp(quality.metrics.icaSpatialImpact.decompositionShape,'rectangular'));
        else
            assert(out.nbchan==3 && NF_ICA_RANK_TEST.fitCalls{1}.nChannels==3);
            assert(strcmp(quality.metrics.icaSpatialImpact.decompositionShape,'square'));
        end
        if strcmp(arithmetic{1},'standard')
            % The public default must reproduce the explicitly requested
            % channel decisions, ICA-cleaned samples and QC measurements.
            NF_ICA_RANK_TEST=state(EEG.data);
            [ordinary,ordinaryReport,ordinaryQuality]=nf_preprocess(EEG, ...
                'rankDeficiency',policy{1},common{:});
            assert(isequaln(ordinary.data,out.data) && isequaln(ordinary.chanlocs,out.chanlocs));
            assert(isequaln(ordinaryReport.ica.rank,report.ica.rank));
            assert(isequaln(ordinaryQuality.metrics,quality.metrics));
        end
    end

    % The channel policy cannot remove explicitly required electrodes.
    % Exhausting that policy preserves the final epochs and records the
    % omitted requested cleaning in both the pipeline report and QC.
    NF_ICA_RANK_TEST=state(EEG.data);
    [out,report,quality]=nf_preprocess(EEG,'rankDeficiency','channels', ...
        'rankProtectedChannels',1:6,common{:},'arithmetic',arithmetic{1});
    assert(out.nbchan==6 && out.trials==8 && out.pnts==128);
    assert(~report.ica.applied && ~report.steps.ica.applied && report.requiresReview);
    assert(strcmp(report.steps.ica.status,'not-applied-rank') && ~isempty(report.steps.ica.reason));
    assert(~isempty(strfind(report.epochs.creation.finalMaterializationStage,'were skipped'))); %#ok<STREMP>
    assert(report.quality.computed && ~quality.metrics.icaSpatialImpact.available);
    assert(strcmp(quality.metrics.icaSpatialImpact.reason,report.steps.ica.reason));
    assert(quality.actions.ica.requiresReview && any(strcmp({quality.alerts.items.code},'ica_not_applied')));
    assert(isempty(NF_ICA_RANK_TEST.fitCalls) && NF_ICA_RANK_TEST.subtractionCalls==0);
end
fprintf('PASS preprocessing rank policy forwarding, protected detector identities, PCA QC and recoverable rank omission.\n');
end

function EEG=recording()
% Six physical channels span three clean, nonconstant independent signals.
n=1024; t=(0:n-1)/n;
sources=sin(2*pi*(1:3)'*t);
mixing=[1 0 0;0 1 0;0 0 1;1 1 0;0 1 1;1 0 1];
EEG=struct('data',mixing*sources,'nbchan',6,'pnts',n,'trials',1, ...
    'srate',128,'xmin',0,'xmax',(n-1)/128,'event',struct('type',{},'latency',{}), ...
    'etc',struct(),'reject',struct(),'chaninfo',struct());
for k=1:6
    theta=-150+50*(k-1);
    EEG.chanlocs(k)=struct('labels',sprintf('C%d',k),'X',cosd(theta), ...
        'Y',sind(theta),'Z',.2+.1*k,'theta',theta,'radius',.4);
end
end

function value=state(training)
value=struct('trainingData',training,'reject',[],'preparationBadLabels',{{}}, ...
    'fitCalls',{{}},'subtractionCalls',0,'lastEogChannels',[],'lastPropertyCount',0);
end

function finish(savedPath,savedDirectory,stage,savedState)
global NF_ICA_RANK_TEST
NF_ICA_RANK_TEST=savedState;
cd(savedDirectory); path(savedPath); rehash;
if exist(stage,'dir')==7, rmdir(stage,'s'); end
end
