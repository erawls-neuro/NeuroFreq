function [L, info, Aused] = hnf_robchol(A, varargin)
% HNF_ROBCHOL  Quiet Cholesky with bounded, reported diagonal-shift repair.
%   Select 'arithmetic','robust' (default) or 'arithmetic','standard'.
%   For a standard positional call, factor A with the requested
%   shift. Standard struct options form the Hermitian factorization in the
%   original units. The bounded repair described below applies to the
%   robust options interface. The shared compute policy can select a
%   qualified factorization. All repair and shift choices are made here.
%   [L,INFO,AUSED] = hnf_robchol(A,OPTS) gives L*L' approximately AUSED.
%   hnf_robchol(A,TOL) retains legacy meaning: add absolute TOL to diagonal.
%   Options: shift=0; repair='shift' or 'none'; symmetry='check' (default)
%   or 'symmetrize'; symmetryTolerance=32*n*eps; relativeFloor=16*n*eps;
%   maxRelativeShift=max(1e-6,128*n*eps); maxIterations=4.
%   The default repair handles roundoff-sized indefiniteness, not arbitrary
%   covariance changes. Larger repairs need explicit maxRelativeShift.
%   relativeFloor is applied only after Cholesky fails; a successful direct
%   factorization is returned unchanged apart from Hermitian roundoff averaging.
%   The repair budget bounds EXTRA shift / max(componentScale(A),shift).
%   No nonfinite-entry substitution and no changes to MATLAB warning state.
% The robust positional interface zeroes nonfinite entries, symmetrizes, and
% retains the original singular-covariance ridge. Struct options opt into
% the bounded repair and diagnostics described above.
[positional,argumentCount,scope,enabled] = hnf_arithmetic_arguments(varargin,1,1); %#ok<ASGLU>
opts = positional{1};
if argumentCount < 2 || isempty(opts), opts=0; end
if ~enabled && ~isstruct(opts)
    hnf_la_scalar(opts,'shift',0,realmax(class(A)));
    % CHOL reads the requested triangle. Preserve that contract for a
    % positional call, including when the unused triangle contains NaN.
    n=size(A,1);
    if size(A,2)~=n, error('hnf:NonSquare','Cholesky requires a square matrix.'); end
    Aused=A;
    if opts~=0
        diagonal=1:n+1:n*n;
        Aused(diagonal)=Aused(diagonal)+opts;
    end
    L=hnf_arithmetic_compute('chol',Aused,'lower');
    if nargout>1
        info=struct('method','chol','repaired',false,'shift',opts, ...
            'requestedShift',opts,'repairShift',0,'scale',1,'attempts',1);
    end
    if nargout>2, Aused=tril(Aused,-1)+tril(Aused)'; end
    return
end
if ~isstruct(opts)
    [L,info,Aused] = classic(A,opts,nargout);
    return
end
hnf_la_check(A); n=size(A,1); ep=eps(class(A));
o=hnf_la_opts(opts,struct('shift',0,'repair','shift','symmetry','check', ...
    'symmetryTolerance',min(1,32*max(1,n)*ep),'relativeFloor',min(1,16*max(1,n)*ep), ...
    'maxRelativeShift',max(1e-6,128*max(1,n)*ep),'maxIterations',4));
hnf_la_scalar(o.shift,'shift',0,realmax(class(A)));
if o.shift>0 && cast(o.shift,'like',A)==0, error('hnf:InvalidOption','shift is below the input precision range.'); end
hnf_la_scalar(o.relativeFloor,'relativeFloor',ep,1);
hnf_la_scalar(o.maxRelativeShift,'maxRelativeShift',0,realmax(class(A)));
hnf_la_scalar(o.maxIterations,'maxIterations',1,100);
if o.maxIterations~=fix(o.maxIterations), error('hnf:InvalidOption','maxIterations must be an integer.'); end
if ~any(strcmp(o.repair,{'none','shift'})), error('hnf:InvalidOption','repair must be none or shift.'); end
if ~enabled
    [Aused,defect]=hnf_unscaled_hermitian(A,o.symmetry,o.symmetryTolerance);
    diagonal=1:n+1:n*n;
    Aused(diagonal)=Aused(diagonal)+o.shift;
    [L,p]=hnf_arithmetic_compute('chol',Aused,'lower'); added=0; tries=1;
    if p~=0
        if ~isfield(opts,'repair') || strcmp(o.repair,'none')
            error('hnf:NotPositiveDefinite','Direct Cholesky factorization failed.');
        end
        % Only an explicitly requested shift repair can alter the covariance.
        eigenvalues=real(eig(Aused)); budget=max(hnf_la_scale(A),o.shift);
        floorValue=o.relativeFloor*max(budget,max(abs(eigenvalues)));
        added=max(floorValue-min(eigenvalues),floorValue);
        original=Aused;
        while p~=0 && tries<=o.maxIterations
            if added>o.maxRelativeShift*budget, error('hnf:ShiftLimit','Required diagonal shift exceeds budget.'); end
            Aused=original; Aused(diagonal)=Aused(diagonal)+added;
            [L,p]=hnf_arithmetic_compute('chol',Aused,'lower'); tries=tries+1;
            if p~=0, added=2*added; end
        end
        if p~=0, error('hnf:FactorizationFailed','Requested Cholesky repair failed.'); end
    end
    if nargout>1
        scale=max(hnf_la_scale(A),o.shift);
        info=struct('method','chol','repaired',added>0,'shift',o.shift+added, ...
            'requestedShift',o.shift,'repairShift',added,'relativeRepairShift',added/scale, ...
            'scale',scale,'symmetryDefect',defect,'attempts',tries,'minimumEigenvalueNormalized',[]);
    end
    return
end
[H,scale,defect]=hnf_la_hermitian(A,o.symmetry,o.symmetryTolerance);
% A single global normalizer can erase valid diagonal directions, e.g.
% diag([1e300 1e-250]). Try CHOL in the original units before allowing
% the relative-ridge procedure to interpret this as rank deficiency.
tinyDiagonal=any(diag(A)~=0 & abs(diag(H))<realmin(class(A)));
if tinyDiagonal && ~any(real(diag(A))>realmax(class(A))-o.shift)
    raw=hermitian_average(A);
    diagonal=1:n+1:n*n;
    raw(diagonal)=raw(diagonal)+o.shift;
    [rawFactor,rawFailure]=hnf_arithmetic_compute('chol',raw,'lower');
    if ~rawFailure && all(isfinite(rawFactor(:)))
        L=rawFactor;
        if nargout>1
            info=struct('method','chol','repaired',false,'shift',o.shift,'requestedShift',o.shift, ...
                'repairShift',0,'relativeRepairShift',0,'scale',scale,'symmetryDefect',defect, ...
                'attempts',1,'minimumEigenvalueNormalized',[]);
        end
        if nargout>2, Aused=raw; end
        return
    end
end
if o.shift>scale, H=H.*(scale/o.shift); scale=cast(o.shift,'like',real(A)); end
shiftN=cast(o.shift,'like',real(A))/scale;
idx=1:n+1:n*n; H(idx)=H(idx)+shiftN;
[Ln,p]=hnf_arithmetic_compute('chol',H,'lower'); autoShift=0; attempts=1; minimumEigenvalue=[];
if p~=0
    if strcmp(o.repair,'none'), error('hnf:NotPositiveDefinite','Cholesky failed and repair is disabled.'); end
    eigenvalues=real(eig(H)); minimumEigenvalue=min(eigenvalues);
    floorN=cast(o.relativeFloor,'like',eigenvalues)*max(1,max(abs(eigenvalues)));
    autoShift=max(floorN-minimumEigenvalue,floorN);
    Hbase=H;
    for k=1:o.maxIterations
        if autoShift>o.maxRelativeShift
            error('hnf:ShiftLimit','Required diagonal shift exceeds maxRelativeShift.');
        end
        H=Hbase; H(idx)=H(idx)+autoShift;
        [Ln,p]=hnf_arithmetic_compute('chol',H,'lower'); attempts=attempts+1;
        if p==0, break; end
        autoShift=2*autoShift;
    end
    if p~=0, error('hnf:FactorizationFailed','Bounded Cholesky repair did not succeed.'); end
end
L=Ln.*sqrt(scale);
if any(~isfinite(L(:))), error('hnf:UnrepresentableOutput','Cholesky factor exceeds the output range.'); end
if nargout>1
    added=hnf_la_rescale(autoShift,scale,1);
    totalShift=double(o.shift)+double(added);
    if ~isfinite(totalShift), error('hnf:UnrepresentableOutput','Total diagonal shift exceeds floating-point range.'); end
    info=struct('method','chol','repaired',autoShift>0,'shift',totalShift, ...
        'requestedShift',o.shift,'repairShift',added,'relativeRepairShift',autoShift, ...
        'scale',scale,'symmetryDefect',defect,'attempts',attempts, ...
        'minimumEigenvalueNormalized',minimumEigenvalue);
end
if nargout>2, Aused=hnf_la_rescale(H,scale,1); end
end

function [L,info,Aused] = classic(A,shift,nout)
% Preserve the legacy positional Cholesky interface: clear nonfinite
% entries, symmetrize, add the physical shift and apply a ridge if required.
% Return the actual matrix when requested.
validateattributes(shift,{'numeric'},{'scalar','real','finite','nonnegative'});
if ~ismatrix(A) || size(A,1)~=size(A,2), error('hnf:Shape','Expected a square matrix.'); end
A(~isfinite(A)) = 0;
A=hermitian_average(A);
n=size(A,1); diagIdx=1:n+1:n*n;
scale=1;
if any(real(diag(A))>realmax(class(A))-shift)
    scale=max(shift,max(abs(real(diag(A)))));
    A=A./scale;
end
A(diagIdx)=A(diagIdx)+shift./scale;
[L,p]=hnf_arithmetic_compute('chol',A,'lower'); ridge=0;
if p
    d=abs(diag(A)); peak=max(d);
    if peak==0
        ridge=eps(class(A))./scale;
    else
        rel=max(1e-8,10*eps(class(A)));
        ridge=max(eps(cast(0,'like',d)),peak .* (rel.*mean(d./peak)));
    end
    if any(real(diag(A))>realmax(class(A))-ridge)
        A=A./peak;
        ridge=ridge./peak;
        scale=scale.*peak;
    end
    A(diagIdx)=A(diagIdx)+ridge;
    L=hnf_arithmetic_compute('chol',A,'lower');
end
L=L.*sqrt(scale);
info=[]; Aused=[];
if nout>1
    info=struct('method','chol','repaired',ridge>0,'shift',shift+ridge*scale, ...
        'requestedShift',shift,'repairShift',ridge*scale,'scale',scale,'attempts',1+(ridge>0));
end
if nout>2
    Aused=A.*scale;
    if any(~isfinite(Aused(:)))
        error('hnf:UnrepresentableOutput','Shifted covariance exceeds the output floating-point range.');
    end
end
end

function A=hermitian_average(A)
% Keep a well-scaled small diagonal in its original units even if a
% different diagonal is near realmax. Average only unequal Hermitian pairs.
idx = A~=A';
if any(idx(:))
    partner = A'; a=A(idx); b=partner(idx);
    midpoint = (a+b)./2;
    risk = ~isfinite(midpoint);
    midpoint(risk) = a(risk)./2 + b(risk)./2;
    A(idx) = midpoint;
end
end
