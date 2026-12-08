function test_nf_ica_rank_options()
% TEST_NF_ICA_RANK_OPTIONS  Exercise both rank policies through nf_cleanic.
% Temporary external-provider doubles expose the requested PCA rank and return
% a known orthonormal model. They make the training subspace differ from the
% analysis data, which independently detects loss of unmodeled signal during
% component removal. These are adapter tests, not solver-performance tests.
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
% Remove only external classifier/removal directories that would otherwise
% create deliberate ambiguous-provenance failures for this isolated fixture.
for name={'pop_subcomp','pop_iclabel','component_properties','min_z','hurst_exponent'}
    resolved=hnf_which_all(name{1});
    if ischar(resolved), resolved=cellstr(resolved); end
    for k=1:numel(resolved)
        directory=fileparts(resolved{k});
        if ~strncmp(directory,root,numel(root)) && ~isempty(strfind(path,directory)) %#ok<STREMP>
            rmpath(directory);
        end
    end
end
[providerDirectory,providerCleanup]=nf_test_ica_rank_providers(stage); %#ok<NASGU>
addpath(providerDirectory,'-begin'); cd(stage); rehash;
assert(strcmp(which('pop_subcomp'),fullfile(providerDirectory,'pop_subcomp.m')));

[EEG,training]=recording();
initialMode=hnf_arithmetic_enabled(); initialRandom=rng;
% Official published ADJUST-family implementations retain their original
% contracts. Reject the incompatible option before inspecting even the EEG
% structure or resolving a provider, including aliases remapped on Octave.
for arithmetic={'robust','standard'}
    for official={'adjust','ADJUST','made','adjustedadjust','adjusted_ADJUST'}
        NF_ICA_RANK_TEST=state(training,[],{}); caught=false;
        try
            nf_cleanic(struct('sentinel',true),official{1},false, ...
                'rankDeficiency','pca','arithmetic',arithmetic{1});
        catch err
            caught=strcmp(err.identifier,'nf_cleanic:IncompatibleRankClassifier');
        end
        assert(caught,'Official rectangular PCA must fail before EEG/provider validation.');
        assert(isempty(NF_ICA_RANK_TEST.fitCalls) && NF_ICA_RANK_TEST.subtractionCalls==0);
        assert(hnf_arithmetic_enabled()==initialMode && isequaln(rng,initialRandom));
    end
end
for arithmetic={'robust','standard'}
    for algorithm={'runica','picard','runamica15'}
        for policy={'channels','pca'}
            for rejected={[],1}
                check_public_case(EEG,training,arithmetic{1},algorithm{1},policy{1},rejected{1});
                assert(isequaln(rng,initialRandom),'Rank handling changed the caller random stream.');
                assert(hnf_arithmetic_enabled()==initialMode,'Arithmetic scope was not restored.');
            end
        end
    end
end

% The ordinary full-rank route and the default channel policy retain the
% established square decomposition and exact no-rejection data path.
full=EEG;
q=(0:full.pnts-1)/full.pnts;
full.data=sin(2*pi*(1:full.nbchan)'*q);
for arithmetic={'robust','standard'}
    args=common(arithmetic{1});
    NF_ICA_RANK_TEST=state([],[],{});
    [unchanged,info,model]=nf_cleanic(full,'iclabel',false, ...
        args{:});
    assert(info.applied && ~info.rank.repairApplied && info.rank.afterRepair==full.nbchan);
    assert(isequal(unchanged.data,full.data) && size(model.icaweights,1)==full.nbchan);

    NF_ICA_RANK_TEST=state(training,[],{});
    [a,ia]=nf_cleanic(EEG,'iclabel',false,args{:});
    NF_ICA_RANK_TEST=state(training,[],{});
    [b,ib]=nf_cleanic(EEG,'iclabel',false,'rankDeficiency','channels', ...
        args{:});
    assert(isequal(a.data,b.data) && isequal(ia.rank.dependentChannelLabels,ib.rank.dependentChannelLabels));
end

% The original QR choice loses a weak above-cutoff mode after selecting
% physical channels. A verified same-size swap should recover all three
% accepted modes without requiring an extra physical channel exclusion.
for arithmetic={'robust','standard'}
    args=common(arithmetic{1}); tau=1e-7;
    q=(0:EEG.pnts-1)/EEG.pnts;
    a=sqrt(2)*sin(2*pi*q); b=sqrt(2)*sin(4*pi*q); c=sqrt(2)*sin(6*pi*q);
    epsilon=sqrt(.75*tau);
    e=EEG; e.nbchan=4; e.chanlocs=e.chanlocs(1:4);
    e.data=[2*a;a+epsilon*b;a-epsilon*b;c];
    NF_ICA_RANK_TEST=state(e.data,[],{});
    [out,info]=nf_cleanic(e,'iclabel',false,'rankDeficiency','channels',args{:});
    assert(info.applied && info.rank.beforeRepair==3 && info.rank.afterRepair==3);
    assert(isequal({out.chanlocs.labels},{'C2','C3','C4'}));
    assert(~info.rank.plan.history(1).accepted && info.rank.plan.history(end).accepted);
    assert(strcmp(info.rank.plan.history(end).action,'swap'));

    % Here no three-channel physical subset can retain the accepted weak
    % direction above tau. One further exclusion gives a valid square model.
    e.data=[a;b;epsilon*c;epsilon*c];
    NF_ICA_RANK_TEST=state(e.data,[],{});
    [out,info]=nf_cleanic(e,'iclabel',false,'rankDeficiency','channels', ...
        'rankProtectedChannels',[1 2],args{:});
    assert(info.applied && info.rank.beforeRepair==3 && info.rank.afterRepair==2);
    assert(info.components.nComponents==2 && isequal({out.chanlocs.labels},{'C1','C2'}));
    assert(isequal(info.rank.dependentChannelLabels,{'C3','C4'}));
    assert(abs(info.training.samplesPerRankSquared-info.training.nRetainedSamples/4)<1e-12);
end

% A channel policy must preserve explicitly required channels. The classifier
% receives a remapped surviving index, never an old input-montage index.
args=common('robust');
NF_ICA_RANK_TEST=state(training,[],{});
[out,info]=nf_cleanic(EEG,'faster',false,'rankDeficiency','channels', ...
    'fasterOptions',struct('eogChannels',6),args{:});
label={out.chanlocs(NF_ICA_RANK_TEST.lastEogChannels).labels};
assert(isequal(label,{'C6'}) && NF_ICA_RANK_TEST.lastPropertyCount==info.components.nComponents);
assert(isequal(info.classification.eogChannelMapping.requestedLabels,{'C6'}));

% If every physical channel is explicitly required, channel removal cannot
% invent a full-rank montage. Preserve the recording with an unapplied status.
NF_ICA_RANK_TEST=state(training,[],{});
[out,info,model]=nf_cleanic(EEG,'iclabel',false,'rankDeficiency','channels', ...
    'rankProtectedChannels',{EEG.chanlocs.labels},args{:});
assert(~info.applied && strcmp(info.status,'not-applied-rank') && ~isempty(info.reason));
assert(isequal(out.data,EEG.data) && isempty(model));
assert(isempty(NF_ICA_RANK_TEST.fitCalls) && NF_ICA_RANK_TEST.subtractionCalls==0);
assert(info.components.nComponents==0 && info.rank.beforeRepair==3);

% Neither policy can create two independent dimensions from an unusable
% training copy. Preserve the original analysis recording without invoking
% a solver, and report that omission explicitly rather than discarding it.
for arithmetic={'robust','standard'}
    args=common(arithmetic{1});
    for policy={'channels','pca'}
        for expectedRank=0:1
            unusable=expectedRank*repmat(sin(2*pi*q),EEG.nbchan,1);
            NF_ICA_RANK_TEST=state(unusable,[],{});
            [out,info,model]=nf_cleanic(EEG,'iclabel',false, ...
                'rankDeficiency',policy{1},args{:});
            assert(~info.applied && strcmp(info.status,'not-applied-rank'));
            assert(strcmp(info.rank.plan.status,'insufficient-rank'));
            assert(info.rank.beforeRepair==expectedRank && info.components.nComponents==0);
            assert(isequal(out.data,EEG.data) && isempty(model));
            assert(isempty(NF_ICA_RANK_TEST.fitCalls) && NF_ICA_RANK_TEST.subtractionCalls==0);
        end
    end
end

% Earlier artifact preparation changes the index space before rank repair.
% The final removal ledger must index the pre-rank labels, not original rows
% or a partially reduced candidate from a provisional repair step.
NF_ICA_RANK_TEST=state(training,[],{'C2'});
[out,info,model]=nf_cleanic(EEG,'iclabel',false,'rankDeficiency','channels', ...
    args{:});
assert(isequal(info.training.preparationBadChannelLabels,{'C2'}));
assert(isequal(info.training.preRankChannelLabels,{'C1','C3','C4','C5','C6'}));
assert(isequal(info.rank.dependentChannelLabels, ...
    info.training.preRankChannelLabels(info.rank.dependentChannelIndices)));
keep=setdiff(1:numel(info.training.preRankChannelLabels),info.rank.dependentChannelIndices,'stable');
assert(isequal({model.chanlocs.labels},info.training.preRankChannelLabels(keep)));
assert(isequal({out.chanlocs.labels},{model.chanlocs.labels}));
assert(isequal(out.etc.badchanlabels,{'C2'}),'Numerical dependence was labeled as an artifact channel.');

check_subtraction_contract();
fprintf('PASS public ICA rank policies, all algorithm adapters, channel maps and preserved PCA residual.\n');
end

function check_public_case(EEG,training,arithmetic,algorithm,policy,rejected)
% Compare public outputs with an independent linear subtraction identity.
global NF_ICA_RANK_TEST
NF_ICA_RANK_TEST=state(training,rejected,{});
args=common(arithmetic);
[out,info,model]=nf_cleanic(EEG,'iclabel',false,'algorithm',algorithm, ...
    'rankDeficiency',policy,args{:});
assert(info.applied && strcmp(info.status,'applied'));
assert(info.rank.beforeRepair==3 && info.rank.afterRepair==3);
assert(info.components.nComponents==3 && info.classification.componentCount==3);
assert(info.components.nRejected==numel(rejected));
assert(numel(NF_ICA_RANK_TEST.fitCalls)==1);
call=NF_ICA_RANK_TEST.fitCalls{1};
assert(strcmp(call.algorithm,algorithm) && call.rank==3);
[found,indices]=ismember({model.chanlocs.labels},{EEG.chanlocs.labels}); assert(all(found));
X=double(EEG.data(indices,:)); W=model.icaweights*model.icasphere; A=model.icawinv;
assert(size(W,1)==3 && size(A,2)==3 && size(A,1)==model.nbchan);
assert(abs(info.training.samplesPerRankSquared-info.training.nRetainedSamples/9)<1e-12);
if strcmp(policy,'pca')
    assert(model.nbchan==EEG.nbchan && call.nChannels==EEG.nbchan);
    assert(size(W,2)==EEG.nbchan && info.rank.finalChannels==EEG.nbchan);
    if strcmp(algorithm,'runamica15'), key='pcakeep'; else, key='pca'; end
    assert(parameter(call.arguments,key,NaN)==3,'Requested reduction rank was not passed to the ICA backend.');
else
    assert(model.nbchan==3 && call.nChannels==3 && info.rank.finalChannels==3);
    assert(numel(info.rank.dependentChannelLabels)==EEG.nbchan-3);
    if ~strcmp(algorithm,'runamica15')
        assert(isnan(parameter(call.arguments,'pca',NaN)),'Square channel repair unexpectedly requested PCA.');
    end
end
if isempty(rejected)
    assert(isequal(out.data,EEG.data(indices,:)) && NF_ICA_RANK_TEST.subtractionCalls==0);
else
    expected=X-A(:,rejected)*(W(rejected,:)*X);
    assert(norm(double(out.data(:))-expected(:))<1e-10*max(1,norm(expected(:))));
    assert(NF_ICA_RANK_TEST.subtractionCalls==1);
    if strcmp(policy,'pca')
        residual=(eye(model.nbchan)-A*W)*X;
        assert(norm(residual,'fro')>1,'The regression fixture contains no out-of-training-subspace signal.');
        observed=(eye(model.nbchan)-A*W)*double(out.data);
        assert(norm(observed-residual,'fro')<1e-10*norm(X,'fro'));
    end
end
assert(size(out.icaweights,1)==3-numel(rejected));
if ~isempty(call.outdir), assert(exist(call.outdir,'dir')~=7,'Temporary AMICA output was retained.'); end
end

function check_subtraction_contract()
% Rejected backprojection is independent of the stored factorization layout.
% Unselected channels and unmodeled residuals must survive unchanged.
global NF_ICA_RANK_TEST
for kind={'single','double'}
    X=reshape(sin(1:5*139),5,139); X=cast(X,kind{1});
    selected=[1 3 5]; W=[1 0 0;0 1 0]; A=[1 0;0 1;0 0];
    for layout=1:2
        e=struct('data',X,'nbchan',5,'pnts',139,'trials',1,'icachansind',selected, ...
            'icawinv',A,'icaact',[],'reject',struct('gcompreject',false(1,2)));
        if layout==1, e.icaweights=eye(2); e.icasphere=W;
        else, e.icaweights=W; e.icasphere=eye(3); end
        before=e.data; expected=double(before); expected(selected,:)= ...
            expected(selected,:)-A(:,1)*(W(1,:)*double(before(selected,:)));
        for arithmetic={'robust','standard'}
            NF_ICA_RANK_TEST=state([],[],{});
            [out,details]=hnf_ica_subtract(e,1,'arithmetic',arithmetic{1});
            tolerance=64*double(eps(kind{1}))*max(1,norm(expected(:)));
            assert(isa(out.data,kind{1}) && norm(double(out.data(:))-expected(:))<=tolerance);
            assert(isequal(out.data([2 4 5],:),before([2 4 5],:)));
            assert(details.residualPreserved && strcmp(details.method,'residual-preserving-subtraction'));
            NF_ICA_RANK_TEST=state([],[],{});
            [unchanged,details]=hnf_ica_subtract(e,[],'arithmetic',arithmetic{1});
            assert(isequal(unchanged.data,before) && strcmp(details.method,'none'));
            assert(NF_ICA_RANK_TEST.subtractionCalls==0);
        end
        % Public ICA intentionally refuses rejection of every component.
        % The internal helper enforces that same precondition before calling
        % a provider whose empty retained-component list is ambiguous.
        NF_ICA_RANK_TEST=state([],[],{}); caught=false;
        try
            hnf_ica_subtract(e,1:2);
        catch err
            caught=strcmp(err.identifier,'nf_cleanic:AllComponentsRejected');
        end
        assert(caught && NF_ICA_RANK_TEST.subtractionCalls==0);
    end
end
% A valid left-inverse model can produce a finite double correction outside
% the original single storage range. Reject that cast overflow explicitly.
v=.75*double(realmax('single'));
W=[1 0 0;-1 1 0]; A=[1 0;1 1;0 0];
assert(isequal(W*A,eye(2)));
for layout=1:2
    e=struct('data',single([v;-v;0]),'nbchan',3,'pnts',1,'trials',1, ...
        'icachansind',1:3,'icawinv',A,'icaact',[], ...
        'reject',struct('gcompreject',false(1,2)));
    if layout==1, e.icaweights=eye(2); e.icasphere=W;
    else, e.icaweights=W; e.icasphere=eye(3); end
    for arithmetic={'robust','standard'}
        NF_ICA_RANK_TEST=state([],[],{}); caught=false;
        try
            hnf_ica_subtract(e,1,'arithmetic',arithmetic{1});
        catch err
            caught=strcmp(err.identifier,'nf_cleanic:NonfiniteComponentSubtraction');
        end
        assert(caught,'Finite double projections must not overflow silently during single storage.');
    end
end
% Exercise a final partial projection block on a longer recording. The
% expected answer is a direct known-coordinate subtraction, including the
% final sample, rather than a copy of the helper's block iteration.
n=350003; X=reshape(sin(1:5*n),5,n);
e=struct('data',X,'nbchan',5,'pnts',n,'trials',1,'icachansind',[1 3 5], ...
    'icaweights',eye(2),'icasphere',[1 0 0;0 1 0], ...
    'icawinv',[1 0;0 1;0 0],'icaact',[],'reject',struct('gcompreject',false(1,2)));
NF_ICA_RANK_TEST=state([],[],{});
[out,details]=hnf_ica_subtract(e,1);
assert(details.residualPreserved && all(out.data(1,:)==0));
assert(isequal(out.data(2:5,:),X(2:5,:)));
assert(out.data(1,end)==0 && out.data(5,end)==X(5,end));
end

function [EEG,training]=recording()
% Three training sources and one analysis-only source with an independent map.
n=1024; t=(0:n-1)/n;
S=sin(2*pi*(1:3)'*t);
M=[1 0 0;0 1 0;0 0 1;1 1 0;0 1 1;1 0 1];
training=M*S;
basis=null(M.'); unmodeled=basis(:,1)*sin(8*pi*t);
EEG=struct('data',training+unmodeled,'nbchan',6,'pnts',n,'trials',1, ...
    'srate',128,'xmin',0,'xmax',(n-1)/128,'event',struct('type','start','latency',1), ...
    'etc',struct(),'reject',struct(),'chaninfo',struct());
for k=1:6
    theta=-150+50*(k-1);
    EEG.chanlocs(k)=struct('labels',sprintf('C%d',k),'X',cosd(theta), ...
        'Y',sind(theta),'Z',.2+.1*k,'theta',theta,'radius',.4);
end
end

function args=common(arithmetic)
% Small deterministic fixture thresholds preserve all training epochs.
args={'trainingEpochLength',1,'minimumTrainingEpochs',2, ...
    'minimumSamplesPerRankSquared',.01,'trainingVoltage',1e6, ...
    'arithmetic',arithmetic};
end

function value=parameter(args,name,fallback)
% Read only the named scalar from an externally observed name/value call.
value=fallback;
for k=1:2:numel(args)
    if ischar(args{k}) && strcmpi(args{k},name), value=args{k+1}; return; end
end
end

function s=state(training,rejected,badLabels)
% Replace all fixture state so repeated cases cannot inherit prior actions.
s=struct('trainingData',training,'reject',rejected,'preparationBadLabels',{badLabels}, ...
    'fitCalls',{{}},'subtractionCalls',0,'lastEogChannels',[],'lastPropertyCount',0);
end

function finish(savedPath,savedDirectory,stage,savedState)
% Restore the caller environment before deleting temporary provider files.
global NF_ICA_RANK_TEST
NF_ICA_RANK_TEST=savedState;
cd(savedDirectory); path(savedPath); rehash;
if exist(stage,'dir')==7, rmdir(stage,'s'); end
end
