function [X, reciprocalCondition, usedSVD, rankA, method] = hnf_la_ls(A, B, o)
% Solve an equilibrated least-squares system with the caller's rank cutoff
% and ridge. Report the effective rank, chosen factorization and condition
% estimate alongside the coefficients.
% Internal: normalized weighted LS, QR then economical SVD (no A'*A).
[m,n] = size(A);
reciprocalCondition = 0; usedSVD = true; rankA = 0; method = 'svd';
if m == 0 || n == 0
    X = zeros(n,size(B,2),'like',A); return;
end
if isfield(o,'conventional') && o.conventional
    % Backslash is the ordinary full-column-rank least-squares operation.
    % Keep the requested truncated/minimum-norm target for deficient or
    % wide designs, including weighted solves within Huber/bisquare IRLS.
    s=hnf_rank_spectrum(A,[o.relativeTolerance o.rcondThreshold],[]);
    cutoff=o.relativeTolerance*s(1);
    rankA=nnz(s>cutoff);
    if m>=n && s(1)>0, reciprocalCondition=s(end)/s(1); end
    if o.ridge>0
        % A is validated full CPU single/double. The class form of EYE
        % also works in Octave; concatenation preserves complex A values.
        X=[A;o.ridgeRoot*eye(n,class(A))] \ [B;zeros(n,size(B,2),'like',B)];
        method='backslash-ridge'; usedSVD=false;
    elseif rankA==n && ~o.exactRelative && reciprocalCondition>o.rcondThreshold
        X=A \ B; method='backslash'; usedSVD=false;
    else
        X=pinv(A,cutoff)*B; method='pinv'; usedSVD=true;
    end
    return
end
if m >= n && o.ridge == 0
    [Q,R] = qr(A,0);
    reciprocalCondition = rcond(R);
    % An estimated 1-norm rcond is not a spectral rank certificate. For an
    % explicit singular-value cutoff inspect singular values on the small R.
    if ~o.exactRelative && reciprocalCondition > max(o.rcondThreshold,o.relativeTolerance)
        X = hnf_arithmetic_compute('trsm',R,Q'*B,'upper');
        if all(isfinite(X(:)))
            usedSVD = false; rankA = n; method = 'qr'; return;
        end
    end
    % SVD of the small R saves work on tall matrices.
    [U,S,V] = svd(R,'econ'); B = Q'*B;
else
    [U,S,V] = svd(A,'econ');
end
s = diag(S); k = min(m,n); s = s(1:k); U = U(:,1:k); V = V(:,1:k);
if isempty(s) || s(1) == 0
    X = zeros(n,size(B,2),'like',A); return;
end
keep = s > cast(o.relativeTolerance,'like',s)*s(1);
rankA = nnz(keep);
if m >= n, reciprocalCondition = double(s(end)/s(1)); end
if o.ridge > 0
    % Ridge is defined on the normalized design; it retains all modes.
    g = s./(s.^2 + cast(o.ridge,'like',s));
    X = hnf_arithmetic_compute('mtimes',V,g.*(U'*B)); method = 'svd-ridge'; usedSVD = false;
else
    X = hnf_arithmetic_compute('mtimes',V(:,keep),(U(:,keep)'*B)./s(keep));
end
if any(~isfinite(X(:)))
    error('hnf:UnrepresentableOutput','Normalized solve could not produce finite coefficients.');
end
end
