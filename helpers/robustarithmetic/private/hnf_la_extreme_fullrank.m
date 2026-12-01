function [X,solved,rankA] = hnf_la_extreme_fullrank(A,Y,absTol,relTol)
% Rescue a full-rank inverse/solve when global normalization can lose a
% small column/row or make the reciprocal of a retained mode overflow.
% For tall A, right scaling preserves the least-squares objective exactly.
% For wide A, left scaling preserves the exact constraints and min norm.
% Square A admits both scalings. Never apply these equivalences to a
% rank-deficient system. When a cutoff trims exactly orthogonal columns or
% rows, use their independently computed physical singular values.
X = []; solved = false; rankA = 0;
[m,n] = size(A);
if isempty(A), return; end
mag = max(abs(real(A)),abs(imag(A)));
nonzero = mag > 0;
if ~any(nonzero(:)), return; end
[~,expA] = log2(mag);
expA = double(expA);
lowest = double(log2(realmin(class(A))));
span = max(expA(nonzero)) - min(expA(nonzero));
if span < -lowest/2, return; end

expA(~nonzero) = -Inf;
row = zeros(m,1);
col = zeros(1,n);
if m >= n
    col = max(expA,[],1)-1;
    if any(~isfinite(col)), return; end
end
if m <= n
    row = max(expA-col,[],2)-1;
    if any(~isfinite(row)), return; end
end
C = shift(A,-row-col);
if any(nonzero(:) & C(:)==0), return; end
s = svd(C);
uncertainty = max(size(C))*double(eps(class(A)))*double(s(1));
smin = double(s(end))-uncertainty;
if smin <= 0, return; end
% Rigorous scaling inequalities for the smallest and largest singular
% values. Margins in C avoid accepting modes at the factorization precision.
logLower = log2(smin) + min(row) + min(col);
logUpper = log2(double(s(1))+uncertainty) + max(row) + max(col);
if ~isempty(absTol)
    allKept = absTol == 0 || logLower > log2(double(absTol));
else
    allKept = relTol == 0 || logLower > log2(double(relTol)) + logUpper;
end
inverse = [];
rankA = min(m,n);
if ~allKept
    % An exactly orthogonal set of physical columns (or rows for a
    % wide matrix) has independent singular directions. Their physical
    % singular values can be compared across exponents without forming
    % either the large value or its possibly underflowing normalized ratio.
    if m >= n, basis = A; else, basis = A'; end
    magnitude = max(abs(real(basis)),abs(imag(basis)));
    [~,e] = log2(max(magnitude,[],1));
    exponents = double(e)-1;
    basis = shift(basis,-exponents);
    gram = basis'*basis;
    diagonal = real(diag(gram));
    if any(diagonal==0) || any(any(gram ~= diag(diagonal))), return; end
    [f,e] = log2(sqrt(diagonal.'));
    e = double(e) + exponents;
    if isempty(absTol)
        peakE = max(e); peakF = max(f(e==peakE));
        [rt,re] = log2(double(relTol));
        [cutF,ce] = log2(double(peakF)*rt);
        cutE = double(ce)+re+peakE;
    else
        [cutF,cutE] = log2(double(absTol));
    end
    keep = (e>cutE) | ((e==cutE) & double(f)>cutF);
    rankA = nnz(keep);
    inverse = basis' ./ diagonal;
    inverse(~keep,:) = 0;
    if m >= n
        col = exponents; row = zeros(m,1);
    else
        inverse = inverse'; row = exponents.'; col = zeros(1,n);
    end
end

if isempty(Y)
    if isempty(inverse)
        if m == n
            inverse = C \ eye(n,class(C));
        elseif m > n
            [Q,R] = qr(C,0);
            inverse = R \ Q';
        else
            [Q,R] = qr(C',0);
            inverse = (R \ Q')';
        end
    end
    X = shift(inverse,-col.'-row.');
else
    % Represent each rescaled RHS near the middle of its exponent span.
    % Scaling every RHS to unit maximum could erase its smallest entries,
    % even where they independently determine a full-rank coefficient.
    magY = max(abs(real(Y)),abs(imag(Y)));
    [~,e] = log2(magY);
    e = double(e) - row;
    high = e; high(magY==0) = -Inf;
    low = e; low(magY==0) = Inf;
    rhs = round((max(high,[],1) + min(low,[],1))/2);
    rhs(~isfinite(rhs)) = 0;
    B = shift(Y,-row-rhs);
    if any(~isfinite(B(:))) || any(magY(:)>0 & B(:)==0), return; end
    if ~isempty(inverse)
        coef = inverse*B;
    elseif m == n
        coef = C \ B;
    elseif m > n
        [Q,R] = qr(C,0);
        coef = R \ (Q'*B);
    else
        [Q,R] = qr(C',0);
        coef = Q*(R' \ B);
    end
    X = shift(coef,rhs-col.');
end
if any(~isfinite(X(:)))
    error('hnf:UnrepresentableOutput','An explicitly retained full-rank solution exceeds the output range.');
end
solved = true;
end

function out = shift(x,exponent)
% Applying the exponent to the mantissa avoids an unrepresentable scale.
[frac,e] = log2(real(x));
out = pow2(frac,cast(double(e)+exponent,'like',e));
if ~isreal(x)
    [frac,e] = log2(imag(x));
    out = complex(out,pow2(frac,cast(double(e)+exponent,'like',e)));
end
end
