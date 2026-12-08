function test_hnf_ica_rank_plan()
% TEST_HNF_ICA_RANK_PLAN  Rank-preserving channels and declared information loss.
% These deterministic signals test the actual population-covariance cutoff,
% not only algebraic rank. The swap example has a failing ordinary QR subset
% and a passing alternative with exactly the same number of channels.
root=fileparts(fileparts(mfilename('fullpath')));
savedPath=path; restorePath=onCleanup(@() path(savedPath)); %#ok<NASGU>
addpath(fullfile(root,'helpers','octavecompat'),fullfile(root,'helpers','robustarithmetic'));
originalRandom=rng;
samples=8192;
s=repmat([1 -1 1 -1],1,samples/4);
t=repmat([1 1 -1 -1],1,samples/4);
u=s.*t;
tolerance=1e-7;
for arithmetic={'robust','standard'}
    args={'arithmetic',arithmetic{1}};
    data=[s;t;u;s;t];
    target=hnf_ica_rank(data,true,args{:});
    [keep,d]=hnf_ica_rank_plan(data,target,[],[],args{:});
    assert(d.success && d.rank==3 && numel(keep)==3);
    assert(isequal(d.removed,setdiff(1:5,keep,'stable')));
    assert(isequal(sort(d.qrPivot),1:5));
    assert(hnf_ica_rank(data(keep,:),true,args{:})==numel(keep));
    assert(d.conditionalInformation==0 && strcmp(d.informationUnits,'nats per sample'));
    assert(d.informationReferenceVariance==tolerance);

    % Dropping a conditionally independent weak signal loses positive
    % resolution-relative information. An exact duplicate loses zero.
    weak=sqrt(0.75*tolerance)*u;
    [keep,weakInfo]=hnf_ica_rank_plan([s;t;weak],2,[],[],args{:});
    assert(weakInfo.success && isequal(keep,[1 2]));
    assert(abs(weakInfo.conditionalInformation-0.5*log1p(0.75))<1e-10);
    [~,duplicateInfo]=hnf_ica_rank_plan([s;t;s],2,[],[],args{:});
    assert(duplicateInfo.conditionalInformation==0);

    % Covariance eigenvalues are [6,1.5*tau,0]. QR chooses channel 1,
    % whose pairing with either other channel has a mode below tau.
    epsilon=sqrt(0.75*tolerance);
    data=[2*s;s+epsilon*t;s-epsilon*t];
    assert(hnf_ica_rank(data,true,args{:})==2);
    [keep,d]=hnf_ica_rank_plan(data,2,zeros(3,1),[],args{:});
    assert(d.success && isequal(keep,[2 3]) && isequal(d.removed,1));
    assert(any(d.initialKeep==1) && ~d.history(1).accepted);
    assert(strcmp(d.history(end).action,'swap') && d.history(end).accepted);
    assert(hnf_ica_rank(data(keep,:),true,args{:})==2);
    assert(d.candidatesScreened>0 && d.fullRankChecks>=2);

    % With two equivalent passing exchanges, discard the channel with the
    % larger existing artifact burden. The information model gives zero
    % loss to both redundant copies, so quality is a true tie-break only.
    data=[2*s;1.01*(s+epsilon*t);s-epsilon*t;s-epsilon*t];
    [keep,d]=hnf_ica_rank_plan(data,2,[0;0;.1;.9],[],args{:});
    assert(d.success && isequal(d.initialKeep,[1 2]) && isequal(keep,[2 3]));
    assert(isequal(d.removed,[1 4]) && d.conditionalInformation==0);

    % A required channel cannot be silently sacrificed. Neither physical
    % two-channel subset containing channel 1 satisfies the same rank rule.
    data=[2*s;s+epsilon*t;s-epsilon*t];
    [keep,d]=hnf_ica_rank_plan(data,2,[],1,args{:});
    assert(isempty(keep) && ~d.success && strcmp(d.status,'no-valid-subset'));
    assert(d.rank==2 && isempty(d.removed) && isequal(d.protectedChannels,1));
    [keep,d]=hnf_ica_rank_plan(data,2,[],1:3,args{:});
    assert(isempty(keep) && ~d.success && isempty(d.removed));

    % A globally retained weak direction can have no physical three-channel
    % subset above tau. A second exclusion retains the two strong channels.
    data=[s;t;epsilon*u;epsilon*u];
    assert(hnf_ica_rank(data,true,args{:})==3);
    [keep,d]=hnf_ica_rank_plan(data,3,zeros(4,1),[1 2],args{:});
    assert(d.success && isequal(keep,[1 2]) && d.rank==2 && d.targetRank==3);
    assert(isequal(d.removed,[3 4]) && strcmp(d.history(end).action,'remove'));
    assert(abs(d.conditionalInformation-0.5*log1p(1.5))<1e-10);

    % Sample blocks have different means. Global centering must retain the
    % between-block signal; independent block centering would erase it.
    block=4096;
    slow=[-ones(1,block) zeros(1,block) ones(1,block)];
    fast=repmat([1 -1],1,3*block/2);
    data=[slow+23;fast-7;slow+11];
    [keep,d]=hnf_ica_rank_plan(data,2,[],[],args{:});
    assert(d.success && numel(keep)==2 && d.history(1).screenRank==2);
    assert(hnf_ica_rank(data(keep,:),true,args{:})==2);

    % Protected rows are expressed in original channel coordinates and may
    % require replacing an otherwise valid QR pivot.
    data=[s;t;s];
    [keep,d]=hnf_ica_rank_plan(data,2,[0;.1;.2],3,args{:});
    assert(d.success && any(keep==3) && ~any(d.removed==3));

    % EEGLAB commonly stores samples as single precision. Planning converts
    % blocks to the same double arithmetic as the accepted rank helper.
    data=single([s;t;u;s;t]);
    [keep,d]=hnf_ica_rank_plan(data,3,[],[],args{:});
    assert(d.success && d.rank==3 && hnf_ica_rank(double(data(keep,:)),true,args{:})==3);
    data=single([2*s;s+epsilon*t;s-epsilon*t]);
    [keep,d]=hnf_ica_rank_plan(data,2,[],[],args{:});
    assert(d.success && isequal(keep,[2 3]) && d.history(end).accepted);
end
assert(isequal(rng,originalRandom),'Channel repair changed the caller random stream.');
end
