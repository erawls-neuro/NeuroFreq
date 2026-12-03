function [P, info] = hnf_robpinv(A, varargin)
% HNF_ROBPINV  Scaled Moore-Penrose inverse; no observation-sized identity.
%   Select 'arithmetic','robust' (default) or 'arithmetic','standard'.
%   With positional inputs standard arithmetic delegates to host pinv.
%   With option structures the chosen numerical cutoff and ridge still
%   apply to the unscaled design.
%   P = hnf_robpinv(A) or hnf_robpinv(A,TOL) retains singular values > TOL
%   in original units, matching pinv's absolute-tolerance convention.
%   Options: absoluteTolerance=[]; relativeTolerance=size*eps;
%   rcondThreshold=1e-12 (double), 1e-5 (single); ridge=0.
%   An explicitly supplied absoluteTolerance uses SVD, so no fast path can
%   bypass it. Relative ridge is defined on A/max-component(A); positive
%   ridge produces a regularized inverse, not a Moore-Penrose inverse.
% In robust mode the original no-options call zeroes nonfinite entries
% and retains its sparse inverse fast path. Struct options request strict input.
[positional,argumentCount,scope,enabled] = hnf_arithmetic_arguments(varargin,1,1); %#ok<ASGLU>
opts = positional{1};
if argumentCount < 2, opts = []; end
if ~enabled && ~isstruct(opts)
    % Use the interpreter's own cutoff, sparse support and nonfinite policy.
    % Avoid a second SVD unless the caller requests rank diagnostics.
    if isempty(opts)
        P = pinv(A);
    else
        P = pinv(A,opts);
    end
    if nargout > 1
        if isempty(opts), rankA = rank(full(A)); else, rankA = rank(full(A),opts); end
        info = struct('method','pinv','rank',rankA,'absoluteTolerance',opts);
    end
    return
end
if ~isstruct(opts)
    A(~isfinite(A)) = 0;
    if enabled && issparse(A) && isempty(opts) && ~isempty(A) && size(A,1)==size(A,2) && ...
            condest(A) < 1/max(1e-8,numel(A)*eps(class(A)))
        P = A \ speye(size(A,1));
        if nargout > 1, info = struct('method','sparse-solve','rank',size(A,1)); end
        return
    end
    if issparse(A), A = full(A); end
end
if isempty(opts), opts=struct; end
if isnumeric(opts), opts=struct('absoluteTolerance',opts); end
exactRelative=isfield(opts,'relativeTolerance');
hnf_la_check(A);
threshold=1e-12; if isa(A,'single'), threshold=1e-5; end
o=hnf_la_opts(opts,struct('absoluteTolerance',[],'relativeTolerance',min(1,max(size(A))*eps(class(A))), ...
    'rcondThreshold',threshold,'ridge',0));
hnf_la_scalar(o.relativeTolerance,'relativeTolerance',0,1);
hnf_la_scalar(o.rcondThreshold,'rcondThreshold',0,1);
hnf_la_scalar(o.ridge,'ridge',0,realmax(class(A)));
if o.ridge>0 && cast(o.ridge,'like',A)==0, error('hnf:InvalidOption','ridge is below the input precision range.'); end
if ~isempty(o.absoluteTolerance), hnf_la_scalar(o.absoluteTolerance,'absoluteTolerance',0,realmax('double')); end
[m,n]=size(A);
if ~enabled
    scale=hnf_la_scale(A); singularValues=hnf_rank_spectrum(A,o.relativeTolerance,o.absoluteTolerance);
    if isempty(singularValues), top=0; else, top=singularValues(1); end
    cutoff=o.absoluteTolerance;
    if isempty(cutoff), cutoff=o.relativeTolerance*top; end
    if o.ridge>0
        % The existing ridge option has units relative to the design scale.
        [U,S,V]=svd(A,'econ'); k=min(m,n); d=diag(S); d=d(1:k);
        gain=d./(d.^2+(sqrt(o.ridge)*scale).^2);
        P=hnf_arithmetic_compute('mtimes',V(:,1:k).*gain',U(:,1:k)');
        method='native-ridge';
    elseif isempty(A)
        P=zeros(n,m,'like',A); method='pinv';
    else
        P=pinv(A,cutoff); method='pinv';
    end
    if nargout>1
        rc=0; if top>0, rc=singularValues(end)/top; end
        info=struct('method',method,'rank',nnz(singularValues>cutoff), ...
            'reciprocalCondition',rc,'scale',1,'relativeTolerance',o.relativeTolerance, ...
            'absoluteTolerance',o.absoluteTolerance,'normalizedSVDCutoff',cutoff,'ridge',o.ridge);
    end
    return
end
scale=hnf_la_scale(A); An=A./scale;
method='svd'; rankA=0; rc=0; actualTolerance=0;
if isempty(A)
    P=zeros(n,m,'like',A);
elseif o.ridge==0 && (~isempty(o.absoluteTolerance) || o.relativeTolerance==0) && isMonomial(A)
    % Isolated nonzero entries have singular values abs(entry), including
    % rectangular and permuted diagonal matrices. No global scale is needed.
    [i,j,d]=find(A);
    cutoff=o.absoluteTolerance;
    if isempty(cutoff), cutoff=0; end
    keep=abs(d)>cutoff;
    P=zeros(n,m,'like',A);
    if any(keep)
        reciprocal=hnf_robdiv(ones(nnz(keep),1,'like',d),d(keep),struct('overflow','allow'));
        if any(~isfinite(reciprocal(:)))
            error('hnf:UnrepresentableOutput','Pseudoinverse exceeds the output floating-point range.');
        end
        P(sub2ind([n m],j(keep),i(keep)))=reciprocal;
    end
    rankA=nnz(keep); method='monomial';
    relative=abs(d./scale);
    if numel(relative)==min(m,n) && any(relative), rc=double(min(relative)/max(relative)); end
    actualTolerance=double(cutoff)/double(scale);
else
    fast=false;
    tinyDirections=any(A(:)~=0 & abs(An(:))<realmin(class(A)));
    if tinyDirections && o.ridge==0
        [P,fast,rankA]=hnf_la_extreme_fullrank(A,[],o.absoluteTolerance,o.relativeTolerance);
        if fast
            method='equilibrated'; rc=0;
        elseif (isempty(o.absoluteTolerance) && o.relativeTolerance<realmin(class(A))) || ...
                (~isempty(o.absoluteTolerance) && double(o.absoluteTolerance)/double(scale)<realmin(class(A)))
            error('hnf:PrecisionLimit','Cannot establish the requested rank after loss of scale separation.');
        end
    end
    equilibrated=fast;
    if fast
        % The solved pseudoinverse is already in original units.
    elseif m>=n && ~exactRelative && o.ridge==0 && isempty(o.absoluteTolerance)
        [Q,R]=qr(An,0); rc=rcond(R);
        if rc>max(o.relativeTolerance,o.rcondThreshold)
            P=hnf_arithmetic_compute('trsm',R,Q','upper');
            fast=all(isfinite(P(:))); method='qr'; rankA=n;
        end
        if ~fast, [U,S,V]=svd(R,'econ'); U=hnf_arithmetic_compute('mtimes',Q,U); end
    elseif m<n && ~exactRelative && o.ridge==0 && isempty(o.absoluteTolerance)
        [Q,R]=qr(An',0); rc=rcond(R);
        if rc>max(o.relativeTolerance,o.rcondThreshold)
            T=hnf_arithmetic_compute('trsm',R,Q','upper'); P=T';
            fast=all(isfinite(P(:))); method='qr-transpose'; rankA=m;
        end
        if ~fast, [U,S,V]=svd(An,'econ'); end
    else
        [U,S,V]=svd(An,'econ');
    end
    if ~fast
        method='svd'; k=min(m,n); s=diag(S); s=s(1:k); U=U(:,1:k); V=V(:,1:k);
        if isempty(o.absoluteTolerance)
            cutoff=o.relativeTolerance*s(1);
        else
            cutoff=double(o.absoluteTolerance)/double(scale);
        end
        keep=s>cutoff; rankA=nnz(keep); actualTolerance=cutoff;
        if s(1)>0, rc=double(s(end)/s(1)); else, rc=0; end
        if o.ridge>0
            g=s./(s.^2+cast(o.ridge,'like',s));
            P=(V.*g')*U'; method='svd-ridge';
        else
            P=hnf_arithmetic_compute('mtimes',V(:,keep)./s(keep)',U(:,keep)');
        end
    end
    if ~equilibrated, P=hnf_la_rescale(P,1,scale); end
end
if nargout>1
    info=struct('method',method,'rank',rankA,'reciprocalCondition',rc, ...
        'scale',scale,'relativeTolerance',o.relativeTolerance, ...
        'absoluteTolerance',o.absoluteTolerance,'normalizedSVDCutoff',actualTolerance,'ridge',o.ridge);
end
end

function yes = isMonomial(A)
% At most one nonzero entry per row and column identifies the permuted
% diagonal case, including a singular matrix. Most dense inputs exit at nnz.
yes=false;
if nnz(A)>min(size(A)), return; end
[i,j]=find(A);
yes=numel(unique(i))==numel(i) && numel(unique(j))==numel(j);
end
