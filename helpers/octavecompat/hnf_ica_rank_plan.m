function [keep, details] = hnf_ica_rank_plan(data, rankValue, quality, protectedIndices, varargin)
% HNF_ICA_RANK_PLAN  Select an identified channel montage for square ICA.
% [keep,details]=hnf_ica_rank_plan(X,r,quality,protectedIndices) plans channel
% exclusions without changing an EEG structure. X is channels-by-samples,
% r is the accepted ICA rank of X, and keep indexes the ORIGINAL rows of X.
% quality is an optional per-channel rejected-epoch fraction (larger is
% worse). Protected channel indices are never removed.
%
% A compatible economy QR first proposes r channels. The numeric-zero QR
% syntax returns a pivot VECTOR in MATLAB R2021a/R2021b and GNU Octave.
% Only a channel-sized factor is pivoted. Globally centered sample blocks
% are reduced by unpivoted, R-only QR, so no sample-by-sample Q is formed.
% Older MATLAB stores Householder data below the diagonal in a one-output
% QR. Extracting triu and cropping are therefore essential here.
%
% A failed proposal is followed by same-size channel swaps, then targeted
% additional exclusions. Candidate screening uses the compact factor. A
% successful result must pass the unchanged HNF_ICA_RANK on actual retained
% samples. No diagonal loading, threshold relaxation or synthetic noise is
% used to make a candidate appear full rank.
%
% Rescue candidates minimize a Gaussian conditional-innovation score for
% discarded channels D given retained channels S:
%   0.5*log(det(I + Cov(X_D | X_S)/tau)), tau=1e-7 microvolt^2.
% It is a resolution-relative Gaussian information-loss estimate in nats
% per sample, rather than a nonparametric mutual-information estimate or a
% measure of neural information. Conditional innovations are calculated
% by least-squares projection of the compact QR factor. Numerical zero
% innovations contribute zero. The reported reference variance is NF's
% existing rank resolution, not an estimate of the sensor noise variance.
%
% When no admissible montage with at least two channels is found, keep=[]
% and details.success=false. The caller can preserve the recording with an
% explicit unsuccessful ICA status. A failed search does not prove that no
% globally optimal multi-channel exchange could exist.
% A top-level call uses 'arithmetic','standard'. Pass 'arithmetic','robust' to opt in.

[~,~,arithmeticGuard] = hnf_arithmetic_arguments(varargin,4,0); %#ok<NASGU>
if nargin<3 || isempty(quality), quality=zeros(size(data,1),1); end
if nargin<4, protectedIndices=[]; end
validate_inputs(data,rankValue,quality,protectedIndices);
channelCount=size(data,1); sampleCount=size(data,2);
quality=double(quality(:)); protectedIndices=sort(unique(double(protectedIndices(:).')));
tolerance=1e-7;
details=struct('success',false,'status','no-valid-subset','targetRank',rankValue, ...
    'rank',rankValue,'eigenvalues',[],'removed',[],'initialKeep',[], ...
    'qrPivot',[],'protectedChannels',protectedIndices,'method','economy QR', ...
    'history',empty_history(),'candidatesScreened',0,'fullRankChecks',0, ...
    'informationMeasure','Gaussian conditional innovation at NF rank resolution', ...
    'informationFormula','0.5*sum(log1p(eig(Cov(discarded | retained))/referenceVariance))', ...
    'informationReferenceVariance',tolerance,'informationUnits','nats per sample', ...
    'informationAssumptions','Gaussian linear conditional model; reference variance is a resolution scale, not measured sensor noise', ...
    'conditionalInformation',NaN,'reason','');
keep=[];
if numel(protectedIndices)>rankValue
    details.reason='Protected channels exceed the accepted rank.';
    [details.rank,details.eigenvalues]=hnf_ica_rank(double(data),true);
    return
end

[factor,scale]=compact_factor(data);
context=struct('factor',factor,'scale',scale,'samples',sampleCount, ...
    'channels',channelCount,'tolerance',tolerance,'quality',quality, ...
    'protected',protectedIndices);
[~,~,pivot]=qr(factor,0);
% Protect the public output contract, including an interpreter unexpectedly
% returning a permutation matrix instead of the documented numeric-zero form.
if ~isvector(pivot) || ~isequal(sort(double(pivot(:).')),1:channelCount)
    error('hnf_ica_rank_plan:PivotContract','Economy QR did not return the expected channel permutation vector.');
end
details.qrPivot=double(pivot(:).');
current=sort(details.qrPivot(1:rankValue));
details.initialKeep=current;
missing=setdiff(protectedIndices,current,'stable');
replace=setdiff(fliplr(details.qrPivot(1:rankValue)),protectedIndices,'stable');
for k=1:numel(missing)
    current(current==replace(k))=missing(k);
end
current=sort(current);
candidate=screen_candidate(context,current,'initial economy QR');
[accepted,entry]=accept_candidate(data,candidate);
details.fullRankChecks=1; details.history=entry;
if accepted
    [keep,details]=finish(details,candidate,entry,'economy QR');
    return
end

% Search the original montage, including channels omitted by the first QR.
% This permits a failed QR proposal to be repaired without further channel
% loss. Explicit channel roles are hard constraints throughout the search.
while numel(current)>=2
    [candidates,~,count]=candidate_search(context,current,'swap');
    details.candidatesScreened=details.candidatesScreened+count;
    [keep,details]=try_candidates(data,candidates,details);
    if details.success, return; end
    if numel(current)==2 || numel(current)<=numel(protectedIndices), break; end
    [candidates,next,count]=candidate_search(context,current,'remove');
    details.candidatesScreened=details.candidatesScreened+count;
    [keep,details]=try_candidates(data,candidates,details);
    if details.success, return; end
    if isempty(next), break; end
    current=next.keep;
end
% Report the original data on failure, not the last unsuccessful candidate.
[details.rank,details.eigenvalues]=hnf_ica_rank(double(data),true);
details.method='economy QR with conditional-information rescue';
details.reason='No passing montage was found by protected single swaps and successive channel exclusions.';
details.removed=[];
end

function validate_inputs(data,rankValue,quality,protected)
% Invalid arguments are programming/data errors, not recoverable rank loss.
if ~isfloat(data) || ~isreal(data) || issparse(data) || ~ismatrix(data) || ...
        size(data,1)<2 || size(data,2)<2 || any(~isfinite(data(:)))
    error('hnf_ica_rank_plan:Data','Expected finite real full single/double channels-by-samples data.');
end
if ~isnumeric(rankValue) || ~isreal(rankValue) || ~isscalar(rankValue) || ...
        ~isfinite(rankValue) || rankValue~=fix(rankValue) || rankValue<2 || rankValue>size(data,1)
    error('hnf_ica_rank_plan:Rank','Expected an integer rank from two through the channel count.');
end
if ~isnumeric(quality) || ~isreal(quality) || numel(quality)~=size(data,1) || any(~isfinite(quality(:)))
    error('hnf_ica_rank_plan:Quality','Quality must contain one finite value per channel.');
end
if ~isnumeric(protected) || ~isreal(protected) || any(~isfinite(protected(:))) || ...
        any(protected(:)~=fix(protected(:))) || any(protected(:)<1 | protected(:)>size(data,1))
    error('hnf_ica_rank_plan:ProtectedChannels','Protected channels must be valid original channel indices.');
end
end

function [factor,scale]=compact_factor(data)
% Preserve the global temporal means and reduce only the additional QR
% workspace. The recording itself and the caller's rank checks remain in
% memory. Uniform scaling is needed only for extreme storage ranges.
channels=size(data,1); samples=size(data,2); peak=max(abs(data(:))); scale=1;
if peak>sqrt(realmax/samples)/2 || (peak>0 && peak<sqrt(realmin)), scale=double(peak); end
means=zeros(channels,1);
for channel=1:channels
    row=double(data(channel,:))/scale;
    if hnf_arithmetic_enabled(), means(channel)=hnf_robmean(row,2,'includenan');
    else, means(channel)=mean(row,2); end
end
factor=zeros(0,channels);
blockSamples=4096;
for first=1:blockSamples:samples
    last=min(samples,first+blockSamples-1);
    block=bsxfun(@minus,double(data(:,first:last))/scale,means).';
    packed=qr([factor;block],0);
    factor=triu(packed(1:min(channels,size(packed,1)),:));
end
end

function candidate=screen_candidate(context,keep,action)
% Use the original sample count in the SVD tolerance. Calling rank(factor)
% directly would change the accepted cutoff when a long recording is reduced.
keep=sort(keep); factor=context.factor(:,keep);
[u,s,~]=svd(factor,'econ'); singular=diag(s);
if isempty(singular), svdRank=0; spacing=0;
else, spacing=max(context.samples,numel(keep))*eps(singular(1)); svdRank=nnz(singular>spacing); end
covariance=(factor.'*factor)/context.samples;
lambda=real(eig(covariance));
covarianceRank=nnz(sqrt(max(lambda,0))>sqrt(context.tolerance)/context.scale);
removed=setdiff(1:context.channels,keep,'stable');
residual=context.factor(:,removed);
if svdRank>0, residual=residual-u(:,1:svdRank)*(u(:,1:svdRank).'*residual); end
lost=svd(residual,'econ');
globalSpacing=max(context.samples,context.channels)*eps(norm(context.factor));
lost(lost<=globalSpacing)=0;
loss=information_loss(lost,context.samples,context.scale,context.tolerance);
eigenvalues=sign(lambda).*(sqrt(abs(lambda))*context.scale).^2;
candidate=struct('keep',keep,'rank',min(svdRank,covarianceRank), ...
    'eigenvalues',eigenvalues,'informationLoss',loss, ...
    'removedQuality',sum(context.quality(removed)),'margin',min(lambda), ...
    'action',action);
end

function value=information_loss(singular,samples,scale,tolerance)
% Stable evaluation of 0.5*log1p(variance/tau), including exactly zero
% residual dimensions. Positive/negative differential-entropy singularities
% are avoided by declaring the comparison's Gaussian resolution model.
value=0;
for k=1:numel(singular)
    if singular(k)==0, continue; end
    ratio=log(singular(k))+log(scale)-0.5*log(samples)-0.5*log(tolerance);
    if ratio>0, value=value+ratio+0.5*log1p(exp(-2*ratio));
    else, value=value+0.5*log1p(exp(2*ratio)); end
end
end

function [passing,next,count]=candidate_search(context,current,kind)
% Screen only channel-sized matrices. Keep passing candidates ordered by
% information loss. A nonpassing candidate is used solely to advance the
% deterministic exclusion search, prioritizing the rank it still retains.
passing=struct([]); next=[]; count=0;
removable=setdiff(current,context.protected,'stable');
if strcmp(kind,'swap'), additions=setdiff(1:context.channels,current,'stable');
else, additions=0; end
for remove=removable
    for add=additions
        keep=current(current~=remove);
        if add~=0, keep=sort([keep add]); end
        candidate=screen_candidate(context,keep,kind);
        count=count+1;
        if candidate.rank==numel(keep)
            passing=[passing candidate]; %#ok<AGROW>
        elseif isempty(next) || better_progress(candidate,next)
            next=candidate;
        end
    end
end
if ~isempty(passing)
    keys=[[passing.informationLoss].' -[passing.removedQuality].' -[passing.margin].'];
    [~,order]=sortrows(keys,[1 2 3]); passing=passing(order);
end
end

function yes=better_progress(first,second)
% A failing intermediate subset must retain as many admissible modes as
% possible before its information-loss and quality tie-breaks are considered.
if first.rank~=second.rank, yes=first.rank>second.rank; return; end
if first.informationLoss~=second.informationLoss, yes=first.informationLoss<second.informationLoss; return; end
if first.removedQuality~=second.removedQuality, yes=first.removedQuality>second.removedQuality; return; end
yes=first.margin>second.margin;
end

function [keep,details]=try_candidates(data,candidates,details)
% Final acceptance always uses actual samples and the shared ICA rank rule.
keep=[];
for k=1:numel(candidates)
    [accepted,entry]=accept_candidate(data,candidates(k));
    details.fullRankChecks=details.fullRankChecks+1;
    details.history(end+1)=entry;
    if accepted
        [keep,details]=finish(details,candidates(k),entry,'economy QR with conditional-information rescue');
        return
    end
end
end

function [accepted,entry]=accept_candidate(data,candidate)
% Centering and all existing SVD/covariance thresholds are owned by the
% shared rank helper. Floating-point differences in screening cannot bypass it.
[rankValue,eigenvalues]=hnf_ica_rank(double(data(candidate.keep,:)),true);
accepted=rankValue==numel(candidate.keep);
entry=struct('action',candidate.action,'retainedIndices',candidate.keep, ...
    'screenRank',candidate.rank,'rank',rankValue, ...
    'eigenvalues',eigenvalues,'conditionalInformation',candidate.informationLoss, ...
    'accepted',accepted);
end

function [keep,details]=finish(details,candidate,entry,method)
% Publish only the final selected montage. Attempted swaps/removals remain
% in the history and never become false final exclusions.
keep=candidate.keep;
details.success=true; details.status='accepted'; details.rank=entry.rank;
details.eigenvalues=entry.eigenvalues;
details.removed=setdiff(1:numel(details.qrPivot),keep,'stable');
details.method=method; details.conditionalInformation=candidate.informationLoss;
details.reason='Retained actual training samples pass the original ICA rank criterion.';
end

function history=empty_history()
% Keep the same fields for ordinary QR success, recovered plans and failure.
history=struct('action',{},'retainedIndices',{},'screenRank',{},'rank',{}, ...
    'eigenvalues',{},'conditionalInformation',{},'accepted',{});
end
