function test_nf_ica_real_providers(eeglabDirectory,picardDirectory,amicaDirectory)
% TEST_NF_ICA_REAL_PROVIDERS  Optional integration with installed ICA solvers.
%
% TEST_NF_ICA_REAL_PROVIDERS(EEGLABDIR,PICARDDIR,AMICADIR) uses actual EEGLAB
% filtering, epoch selection, decomposition bookkeeping, interpolation and
% rereferencing. PICARDDIR contains the released Picard MATLAB functions;
% AMICADIR contains pop_runamica and a runnable AMICA binary. No providers are
% downloaded or replaced by this test. Omit AMICADIR to exclude AMICA.
%
% Native nfADJUST performs component classification. These deliberately
% short solver runs establish API, shape and signal-preservation contracts,
% not convergence, physiological validity or solver performance. The
% deterministic adapter regressions remain test_nf_ica_rank_options.
if nargin<2
    fprintf(['SKIP test_nf_ica_real_providers: provide installed EEGLAB ' ...
        'and Picard directories (and optionally AMICA).\n']);
    return
end
root=fileparts(fileparts(mfilename('fullpath')));
savedPath=path; savedDirectory=pwd; savedRandom=rng;
stage=tempname; mkdir(stage);
restore=onCleanup(@() finish(savedPath,savedDirectory,savedRandom,stage)); %#ok<NASGU>
if nargin<3, amicaDirectory=''; end
addpath(genpath(fullfile(eeglabDirectory,'functions')));
addpath(genpath(fullfile(eeglabDirectory,'plugins','firfilt')));
addpath(genpath(fullfile(eeglabDirectory,'plugins','dipfit')));
addpath(picardDirectory);
if ~isempty(amicaDirectory), addpath(amicaDirectory,'-begin'); end
addpath(root,fullfile(root,'preprocessing'), ...
    fullfile(root,'preprocessing','hnf_preprocessing'), ...
    fullfile(root,'helpers','octavecompat'), ...
    fullfile(root,'helpers','robustarithmetic'), ...
    fullfile(root,'setutilities','hnf_setutilities'));
cd(stage); rehash;
for name={'pop_eegfiltnew','pop_subcomp','hnf_runica','picard','nfADJUST'}
    location=which(name{1});
    assert(~isempty(location) && isempty(strfind(location,'ica_rank_options')), ... %#ok<STREMP>
        'A real provider is required for %s.',name{1});
end

EEG=recording();
algorithms={'runica','picard'};
if ~isempty(amicaDirectory), algorithms{end+1}='runamica15'; end
for arithmetic={'robust','standard'}
    for algorithm=algorithms
        for policy={'channels','pca'}
            [out,info,model]=nf_cleanic(EEG,'nfadjust',false, ...
                'algorithm',algorithm{1},'rankDeficiency',policy{1}, ...
                'trainingPower',[-200 100],'trainingVoltage',1e6, ...
                'minimumTrainingEpochs',2,'minimumSamplesPerRankSquared',1, ...
                'runicaStop',1e-4,'picardMaxIterations',30, ...
                'picardTolerance',1e-5,'amicaMaxIterations',5, ...
                'amicaThreads',1,'amicaProcesses',1, ...
                'adjustOptions',struct('epochLength',1,'emitWarnings',false), ...
                'arithmetic',arithmetic{1});
            assert(info.applied && info.rank.afterRepair==3);
            assert(info.components.nComponents==3 && size(model.icaweights,1)==3);
            assert(all(isfinite(model.icaweights(:))) && all(isfinite(out.data(:))));
            [found,indices]=ismember({model.chanlocs.labels},{EEG.chanlocs.labels});
            assert(all(found));
            W=double(model.icaweights)*double(model.icasphere);
            A=double(model.icawinv); X=double(EEG.data(indices,:));
            rejected=info.components.rejected;
            if isempty(rejected)
                assert(isequal(out.data,EEG.data(indices,:)));
            elseif strcmp(policy{1},'pca')
                expected=X-A(:,rejected)*(W(rejected,:)*X);
                assert(norm(double(out.data(:))-expected(:))< ...
                    1e-9*max(1,norm(expected(:))));
            end
            if strcmp(policy{1},'pca'), assert(size(W,2)==6 && out.nbchan==6);
            else, assert(size(W,2)==3 && out.nbchan==3); end
            fprintf('PASS real nf_cleanic %s / %s / %s: %d rejected.\n', ...
                algorithm{1},policy{1},arithmetic{1},numel(rejected));
        end
    end
end

% Actual EEGLAB finalization must rebuild the input montage after physical
% channel repair, and preserve that montage with PCA. Common-average output
% is expected to be rank deficient: this occurs after fitting and cleaning.
for policy={'channels','pca'}
    [out,report,quality]=nf_preprocess(EEG, ...
        'channelMethod','none','precleanMethod','none', ...
        'icaMethod','nfadjust','icaAlgorithm','picard', ...
        'rankDeficiency',policy{1},'resample',EEG.srate,'notch',0, ...
        'epochDetectors',{'none'},'localInterp',false, ...
        'globalInterpolation',true,'rereference',true, ...
        'qualityCompute',true,'minimumTrainingEpochs',2, ...
        'minimumSamplesPerRankSquared',1,'icaTrainingPower',[-200 100], ...
        'picardMaxIterations',30,'picardTolerance',1e-5, ...
        'adjustOptions',struct('epochLength',1,'emitWarnings',false));
    assert(report.steps.ica.applied && report.quality.computed && ~isfield(quality,'error'));
    assert(out.nbchan==EEG.nbchan && isequal({out.chanlocs.labels},{EEG.chanlocs.labels}));
    assert(out.trials>1 && isempty(out.icaweights) && all(isfinite(out.data(:))));
    execution=report.channels.finalization.interpolationExecution;
    if exist('OCTAVE_VERSION','builtin') && strcmp(policy{1},'pca')
        assert(report.channels.finalization.nMissingBeforeInterpolation==1 && execution.adapterApplied);
        assert(~isempty(execution.providerSHA256));
    else
        assert(~execution.adapterApplied);
    end
    residual=mean(double(out.data),1);
    % EEGLAB's option_single storage can round each rereferenced channel
    % independently. Test the algebra at the returned storage precision.
    rounding=64*eps(class(out.data))*max(1,max(abs(double(out.data(:)))));
    assert(max(abs(residual(:)))<rounding);
    fprintf('PASS real nf_preprocess %s with interpolation, rereferencing and QC.\n',policy{1});
end
end

function EEG=recording()
EEG=eeg_emptyset; n=4096; t=(0:n-1)/128;
sources=[8*sin(2*pi*7*t)+2*cos(2*pi*11*t); ...
    5*sign(sin(2*pi*3.1*t))+.2*cos(2*pi*23*t); ...
    6*sin(2*pi*5.3*t).^3+cos(2*pi*17*t)];
mixing=[1 0 0;0 1 0;0 0 1;1 1 0;0 1 1;1 0 1];
EEG.data=mixing*sources; EEG.nbchan=6; EEG.pnts=n; EEG.trials=1;
EEG.srate=128; EEG.xmin=0; EEG.xmax=(n-1)/EEG.srate;
xyz=[1 0 0;0 1 0;0 0 1;-1 0 0;0 -1 0;0 0 -1];
for k=1:6
    EEG.chanlocs(k)=struct('labels',sprintf('C%d',k),'X',xyz(k,1), ...
        'Y',xyz(k,2),'Z',xyz(k,3),'type','EEG');
end
EEG=eeg_checkset(EEG);
end

function finish(savedPath,savedDirectory,savedRandom,stage)
cd(savedDirectory); path(savedPath); rng(savedRandom); rehash;
if exist(stage,'dir')==7, rmdir(stage,'s'); end
end
