function results=test_nf_ica_classifier_providers(eeglabDirectory,adjustDirectory,madeDirectory,fasterDirectory,maraDirectory)
% TEST_NF_ICA_CLASSIFIER_PROVIDERS  Optional real-provider dimension contracts.
% RESULTS=TEST_NF_ICA_CLASSIFIER_PROVIDERS(EEGLABDIR,ADJUSTDIR,MADEDIR,
% FASTERDIR,MARADIR) tests installed, unmodified providers on a synthetic
% 32-electrode / 16-component decomposition. Pass the directories containing
% ADJUST.m, adjusted_ADJUST.m, component_properties.m and MARA.m respectively;
% empty optional directories skip those providers. No dependency is fetched.
% EEGLABDIR must include its DIPFIT and firfilt plugins. Its installed
% ICLabel feature extractor is tested when present.
%
% Both compact and full-sphere rectangular ICA factorizations are exercised
% for component-aware providers. Official ADJUST/MADE are tested only with a
% separate square decomposition; PCA selections must fail the early policy
% guard. No provider source is rewritten or adapted. Full MADE and MARA
% additionally run in MATLAB when their required toolbox functions are
% available. Their released MATLAB-specific APIs are not emulated in Octave
% by this test. ICLabel's genuine feature extraction is tested; neural-network
% inference is a separate provider/runtime contract.
% These checks establish dimensions and dependency isolation, not biological
% validation, numerical equivalence to full-rank ICA, or classifier accuracy.
results=struct();
if nargin<1 || isempty(eeglabDirectory)
    fprintf('SKIP real classifier contracts: supply an installed EEGLAB directory.\n');
    return
end
if nargin<2, adjustDirectory=''; end
if nargin<3, madeDirectory=''; end
if nargin<4, fasterDirectory=''; end
if nargin<5, maraDirectory=''; end
root=fileparts(fileparts(mfilename('fullpath')));
savedPath=path; savedRandom=rng; savedVisibility=get(0,'defaultfigurevisible');
savedFigures=findall(0,'Type','figure'); stage=tempname; mkdir(stage);
restore=onCleanup(@() finish(savedPath,savedRandom,savedVisibility,savedFigures,stage)); %#ok<NASGU>
if exist('OCTAVE_VERSION','builtin')
    pkg('load','signal'); pkg('load','statistics');
end
addpath(genpath(fullfile(eeglabDirectory,'functions')));
addpath(fullfile(eeglabDirectory,'plugins','dipfit'), ...
    fullfile(eeglabDirectory,'plugins','firfilt'));
addpath(fullfile(root,'helpers','octavecompat'), ...
    fullfile(root,'helpers','robustarithmetic'), ...
    fullfile(root,'preprocessing'),fullfile(root,'preprocessing','hnf_preprocessing'));
directories={adjustDirectory,madeDirectory,fasterDirectory,maraDirectory};
for k=1:numel(directories)
    if ~isempty(directories{k}), addpath(directories{k}); end
end
iclabelDirectory=fullfile(eeglabDirectory,'plugins','ICLabel');
if exist(iclabelDirectory,'dir')==7, addpath(iclabelDirectory); end
set(0,'defaultfigurevisible','off');
[EEG,unmixing]=recording(eeglabDirectory);
nComponents=size(unmixing,1);
names={'ADJUST','adjusted_ADJUST','beall_horizontal', ...
    'beall_blink_detection','MARA_extract_time_freq_features'};
sources=cellfun(@which,names,'UniformOutput',false);
hashes=cell(size(sources));
for k=1:numel(sources)
    if ~isempty(sources{k}), hashes{k}=hnf_file_sha256(sources{k}); end
end

% Established classifiers retain their released implementations. A full-rank
% square recording tests their existing contracts without any layout changes.
square=recording(eeglabDirectory,EEG.nbchan);
if ~isempty(adjustDirectory)
    hnf_validate_ica_classifier('adjust','channels','test_nf_ica_classifier_providers');
    outputs=cell(1,24);
    [outputs{:}]=ADJUST(square,fullfile(stage,'ADJUST_square.txt'));
    assert(all(outputs{1}>=1 & outputs{1}<=square.nbchan));
    assert(all(cellfun(@numel,outputs([7 10 13 16 19 22 24]))==square.nbchan));
    results.adjustSquare='passed';
    fprintf('PASS unchanged genuine ADJUST square-ICA contract.\n');
end
if ~isempty(madeDirectory)
    hnf_validate_ica_classifier('adjustedadjust','channels','test_nf_ica_classifier_providers');
    horizontal=beall_horizontal(1:square.nbchan,square.icawinv.',square.chanlocs,square.nbchan);
    blink=beall_blink_detection(1:square.nbchan,square.icawinv.',square.chanlocs,square.nbchan);
    assert(all(horizontal>=1 & horizontal<=square.nbchan));
    assert(all(blink>=1 & blink<=square.nbchan));
    results.madeSquareSpatial='passed';
    if ~exist('OCTAVE_VERSION','builtin') && exist('fitlm','file')==2 && exist('findpeaks','file')==2
        outputs=cell(1,24);
        [outputs{:}]=adjusted_ADJUST(square,fullfile(stage,'MADE_square.txt'));
        assert(all(outputs{1}>=1 & outputs{1}<=square.nbchan));
        assert(all(cellfun(@numel,outputs([7 10 13 16 19 22 24]))==square.nbchan));
        results.madeSquareFull='passed';
    else
        results.madeSquareFull='skipped: released fitlm/findpeaks MATLAB contracts required';
    end
    fprintf('PASS unchanged genuine MADE square spatial-rescue contracts.\n');
end

for compact=[false true]
    if compact
        EEG.icaweights=diag(linspace(.7,1.3,nComponents));
        EEG.icasphere=EEG.icaweights\unmixing;
        factorization='compact sphere';
    else
        EEG.icaweights=unmixing; EEG.icasphere=eye(EEG.nbchan);
        factorization='full sphere';
    end
    EEG.icaact=[];
    for method={'adjust','adjustedadjust'}
        try
            hnf_validate_ica_classifier(method{1},'pca','test_nf_ica_classifier_providers');
            error('test_nf_ica_classifier_providers:MissingFailure','Published classifier accepted PCA.');
        catch problem
            assert(strcmp(problem.identifier,'test_nf_ica_classifier_providers:IncompatibleRankClassifier'));
        end
    end
    if ~isempty(fasterDirectory)
        if exist('nanmean','file')==2
            properties=component_properties(EEG,[],[]);
            assert(isequal(size(properties),[nComponents 5]));
            results.faster='passed';
            fprintf('PASS genuine FASTER component properties: %s.\n',factorization);
        else
            results.faster='skipped: released FASTER requires nanmean';
        end
    end
    [rejected,classification]=nfADJUST(EEG,'emitWarnings',false);
    assert(classification.componentCount==nComponents);
    assert(all(rejected>=1 & rejected<=nComponents));
    rejected=hnf_ADJUST(EEG,0);
    assert(all(rejected>=1 & rejected<=nComponents));
    results.native='passed';
    if exist('ICL_feature_extractor','file')==2
        % Exercise both ICLabel's private common-average rereferencing and
        % its existing-average branch; neither may invent electrode ICs.
        for reference={'common','average'}
            view=EEG; view.ref=reference{1};
            features=ICL_feature_extractor(view,true);
            assert(numel(features)==3);
            assert(all(cellfun(@(f) size(f,4),features)==nComponents));
        end
        results.iclabelFeatures='passed';
        fprintf('PASS genuine ICLabel topography/PSD/autocorrelation: %s.\n',factorization);
    end
    if ~isempty(maraDirectory)
        if ~exist('OCTAVE_VERSION','builtin') && exist('classify','file')==2 && exist('lsqcurvefit','file')==2
            [rejected,information]=MARA(EEG);
            assert(all(rejected>=1 & rejected<=nComponents));
            assert(numel(information.posterior_artefactprob)==nComponents);
            assert(isequal(size(information.normfeats),[6 nComponents]));
            results.mara='passed';
        else
            results.mara='skipped: released MARA requires MATLAB classify and lsqcurvefit';
        end
    end
end
for k=1:numel(sources)
    if ~isempty(sources{k}), assert(strcmp(hashes{k},hnf_file_sha256(sources{k}))); end
end
disp(results);
end

function [EEG,W]=recording(eeglabDirectory,r)
% Real standard coordinates cover all scalp zones in the upstream formulas.
if nargin<2, r=16; end
file=fullfile(eeglabDirectory,'plugins','dipfit','standard_BEM','elec','standard_1005.ced');
fid=fopen(file,'r'); assert(fid>=0,'The EEGLAB DIPFIT standard montage is required.');
guard=onCleanup(@() fclose(fid)); %#ok<NASGU>
raw=textscan(fid,'%f%s%f%f%f%f%f%f%f%f%s');
locations=struct('labels',raw{2},'theta',num2cell(raw{3}), ...
    'radius',num2cell(raw{4}),'X',num2cell(raw{5}), ...
    'Y',num2cell(raw{6}),'Z',num2cell(raw{7}));
labels={'Fp1','Fp2','F7','F3','Fz','F4','F8','FC5','FC1','FC2','FC6', ...
    'T7','C3','Cz','C4','T8','CP5','CP1','CP2','CP6','P7','P3','Pz','P4', ...
    'P8','PO7','PO3','POz','PO4','PO8','O1','O2'};
[found,indices]=ismember(labels,{locations.labels}); assert(all(found));
rng(41); c=numel(labels); fs=256; n=fs*30; t=(0:n-1)/fs;
A=randn(c,r); W=pinv(A); sources=randn(r,n);
for k=1:r, sources(k,:)=sources(k,:)+(.2+.05*k)*sin(2*pi*(k+2)*t); end
sources(2,1:40:end)=sources(2,1:40:end)+6;
EEG=eeg_emptyset(); EEG.data=reshape(A*sources,c,fs,[]);
EEG.nbchan=c; EEG.pnts=fs; EEG.trials=30; EEG.srate=fs;
EEG.xmin=0; EEG.xmax=(fs-1)/fs;
EEG.chanlocs=reshape(locations(indices),1,[]); EEG.icachansind=1:c;
EEG.icaweights=W; EEG.icasphere=eye(c); EEG.icawinv=A; EEG.icaact=[];
end

function finish(savedPath,savedRandom,savedVisibility,savedFigures,stage)
% Close only figures opened by this optional test, preserving user figures.
figures=findall(0,'Type','figure'); created=setdiff(figures,savedFigures);
if ~isempty(created), close(created); end
set(0,'defaultfigurevisible',savedVisibility);
path(savedPath); rng(savedRandom); rehash;
if exist(stage,'dir')==7, rmdir(stage,'s'); end
end
