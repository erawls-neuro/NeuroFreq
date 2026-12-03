function [state, mu, sd] = hnf_robmoments(X, varargin)
% HNF_ROBMOMENTS  Mergeable translated/scaled running mean and SD.
%   'arithmetic','standard' merges ordinary batch means and centered sums of squares
%   in original units. Finite version-2 states can be resumed in either mode.
%   An overflowed conventional state can be continued in conventional mode.
%   state = hnf_robmoments(X,[]) starts; X is observations-by-variables.
%   [state,mu,sd] = hnf_robmoments(X,state,opts) adds a batch.
%   [state,mu,sd] = hnf_robmoments([],state,opts) reads without adding data.
%   opts.nonfinite='error' | 'omit' (per variable); opts.normalization=0
%   uses sample SD, =1 uses population SD. opts.overflow='error' | 'allow'
%   | 'saturate' applies to requested SD. Counts are exact doubles up to 2^53.
%   A per-variable origin retains small variations around a large DC offset;
%   scaled centered sums avoid sum(X.^2)-n*mean(X).^2 cancellation. If a
%   difference from the origin would overflow, that column uses origin zero.
%   State is O(nVariables). Chunk size may change rounding. This is numerical
%   stabilization, not an outlier-robust estimator or compensated streaming
%   sum. Extreme signed cancellation can lose low-order mean contributions
%   (e.g., the 1 in [1e16;1;-1e16]); central-variance stability is the target.
%   Do not edit state fields.
[positional,argumentCount,scope,enabled] = hnf_arithmetic_arguments(varargin,1,2); %#ok<ASGLU>
state = positional{1};
opts = positional{2};
if argumentCount<2, state = []; end
if argumentCount<3, opts = []; end
stable=enabled;
if ~stable && ~isfield(opts,'overflow'), opts.overflow='allow'; end
o = hnf_aux_options(opts,struct('nonfinite','error','normalization',0,'overflow','error'));
if ~any(strcmp(o.nonfinite,{'error','omit'})) || ...
        ~isscalar(o.normalization) || ~isreal(o.normalization) || ...
        ~any(o.normalization==[0 1]) || ~any(strcmp(o.overflow,{'error','allow','saturate'}))
    error('hnf:Options','Invalid running-moment options.');
end
readOnly = isequal(size(X),[0 0]) && ~isempty(state);
if ~readOnly
    hnf_aux_real(X);
    if ~ismatrix(X), error('hnf:Shape','X must be observations-by-variables.'); end
    p = size(X,2);
end
if isempty(state)
    if isempty(X), error('hnf:Empty','Initialization requires a nonempty batch.'); end
    z = zeros(1,p,'like',X);
    state = struct('version',2,'count',zeros(1,p),'origin',z,'scale',z, ...
        'meanScaled',z,'m2Scaled',z);
else
    validate_state(state,stable);
    if ~readOnly && (size(X,2)~=numel(state.count) || ~strcmp(class(X),class(state.scale)))
        error('hnf:State','Batch variable count and precision must match the state.');
    end
end
if ~stable
    if ~readOnly && size(X,1)>0
        state=ordinary_batch(X,state,o.nonfinite);
    end
    if nargout>1
        mu=state.origin+state.scale.*state.meanScaled;
        mu(state.count==0)=NaN;
    end
    if nargout>2
        denom=state.count-(o.normalization==0);
        m2=(state.m2Scaled.*state.scale).*state.scale;
        sd=sqrt(m2./max(denom,1));
        sd(denom<=0)=NaN;
        [sd,~]=stat_overflow(sd,o.overflow);
    end
    return
end
if ~readOnly && size(X,1)>0
    good = isfinite(X);
    if strcmp(o.nonfinite,'error') && any(~good(:))
        error('hnf:Nonfinite','Running-moment input must be finite.');
    end
    X(~good) = 0; nb = sum(good,1);
    [~,first] = max(good,[],1);
    ob = X(sub2ind(size(X),first,1:p));
    D = X-ob; D(~good) = 0;
    badDifference = any(~isfinite(D),1);
    ob(badDifference) = 0; D(:,badDifference) = X(:,badDifference);
    sb = max(abs(D),[],1); safe = sb; safe(safe==0) = 1;
    U = D./safe; mb = sum(U,1)./max(nb,1);
    D = U-mb; D(~good) = 0; m2b = sum(D.^2,1);
    na = state.count; nt = na+nb;
    if any(nt>flintmax), error('hnf:CountOverflow','Count exceeds exact double integer range.'); end
    origin = state.origin; origin(na==0) = ob(na==0);
    da = state.origin-origin; da(na==0) = 0; db = ob-origin;
    needZeroOrigin = ~isfinite(db);
    origin(needZeroOrigin) = 0;
    da(needZeroOrigin) = state.origin(needZeroOrigin);
    db(needZeroOrigin) = ob(needZeroOrigin);
    s = max(max(state.scale,sb),max(abs(da),abs(db)));
    safe = s; safe(safe==0) = 1;
    ra = state.scale./safe; rb = sb./safe;
    ma = da./safe+state.meanScaled.*ra; ma(na==0) = 0;
    mb = db./safe+mb.*rb;
    delta = mb-ma; fraction = nb./max(nt,1);
    mergedMean = ma+delta.*fraction;
    mergedM2 = state.m2Scaled.*ra.^2+m2b.*rb.^2+delta.^2.*(na.*fraction);
    if any(~isfinite(mergedMean)) || any(~isfinite(mergedM2))
        error('hnf:StateOverflow','Running centered moments exceed the state precision range.');
    end
    active = nb>0;
    state.count(active) = nt(active); state.origin(active) = origin(active);
    state.scale(active) = s(active); state.meanScaled(active) = mergedMean(active);
    state.m2Scaled(active) = max(mergedM2(active),0);
end
if nargout>1
    mu = state.origin+state.scale.*state.meanScaled; mu(state.count==0) = NaN;
    retry = isinf(mu) & state.scale>0;
    if any(retry)
        mu(retry) = state.scale(retry).*(state.meanScaled(retry)+ ...
            state.origin(retry)./state.scale(retry));
    end
    if any(isinf(mu)), error('hnf:Overflow','Requested mean is not representable.'); end
end
if nargout>2
    denom = state.count-(o.normalization==0);
    sd = state.scale.*sqrt(state.m2Scaled./max(denom,1)); sd(denom<=0) = NaN;
    overflow = isinf(sd);
    if any(overflow)
        if strcmp(o.overflow,'error'), error('hnf:Overflow','Requested SD is not representable.'); end
        if strcmp(o.overflow,'saturate'), sd(overflow)=realmax(class(state.scale)); end
    end
end
end

function s = ordinary_batch(x,s,nonfinite)
% Accumulate central moments in physical units with the ordinary two-batch
% formula. Version-2 states from the scaled implementation can be resumed.
keep=isfinite(x);
if strcmp(nonfinite,'error') && any(~keep(:))
    error('hnf:Nonfinite','Running-moment input must be finite.');
end
x(~keep)=NaN;
nb=sum(keep,1); active=nb>0;
if ~any(active), return; end
na=s.count; nt=na+nb;
if any(nt>flintmax), error('hnf:CountOverflow','Count exceeds exact double integer range.'); end
batchMean=mean(x,1,'omitnan');
centered=x-batchMean;
centered(~keep)=0;
batchM2=sum(centered.^2,1);
newMean=batchMean; newM2=batchM2;
both=active & na>0;
if any(both)
    oldMean=s.origin(both)+s.scale(both).*s.meanScaled(both);
    oldM2=(s.m2Scaled(both).*s.scale(both)).*s.scale(both);
    difference=batchMean(both)-oldMean;
    fraction=nb(both)./nt(both);
    newMean(both)=oldMean+difference.*fraction;
    newM2(both)=oldM2+batchM2(both)+difference.^2.*(na(both).*fraction);
end
s.count(active)=nt(active);
s.origin(active)=0; s.scale(active)=1;
s.meanScaled(active)=newMean(active); s.m2Scaled(active)=newM2(active);
s.arithmetic='conventional';
end

function validate_state(s,stable)
% Check the version and fields of a running moment state before combining it
% with a new batch. A mismatched state would mix incompatible units or
% counts.
fields = {'version','count','origin','scale','meanScaled','m2Scaled'};
if ~isstruct(s) || ~isscalar(s) || ~all(isfield(s,fields)) || ~isequal(s.version,2)
    error('hnf:State','Invalid running-moment state.');
end
if ~isa(s.count,'double') || ~isrow(s.count) || any(~isfinite(s.count)) || ...
        any(s.count<0 | s.count~=fix(s.count) | s.count>flintmax)
    error('hnf:State','Invalid running counts.');
end
for k=3:numel(fields)
    A = s.(fields{k}); hnf_aux_real(A);
    % An unscaled state can contain an honest IEEE overflow from an
    % earlier conventional batch. Only that mode can resume such a state.
    allowNonfinite = ~stable && k>=5 && isfield(s,'arithmetic') && ...
        strcmp(s.arithmetic,'conventional');
    if ~isequal(size(A),size(s.count)) || (~allowNonfinite && any(~isfinite(A))) || ...
            ~strcmp(class(A),class(s.scale))
        error('hnf:State','Invalid running-moment fields.');
    end
end
if any(s.scale<0) || any(s.m2Scaled<0)
    error('hnf:State','Invalid scale or centered sum of squares.');
end
end
