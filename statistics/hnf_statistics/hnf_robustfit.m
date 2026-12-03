function b = hnf_robustfit(X,y, varargin)
% Fit an intercept and slopes by bisquare regression. Robust arithmetic
% equilibrates finite variables and restores coefficient units; both
% arithmetic modes use the same estimator.
% Coefficient-only default robustfit used by nf_stregress. Octave releases
% without robustfit use a Tukey bisquare M-estimate with leverage adjustment.
[varargin, arithmeticGuard, useRobust] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
if ~isempty(varargin), error('NeuroFreq:UnknownOption','Unexpected trailing arguments.'); end
% The statistical estimator is bisquare in either arithmetic mode.
% Extreme units can make QR rank tests and residual scales fail even when
% the coefficients are estimable. Fit in comparable units and back-transform.
if useRobust && all(isfinite(X(:))) && all(isfinite(y(:)))
    [X,xScale] = hnf_stats_scale(X);
    [y,yScale] = hnf_stats_scale(y(:));
    b = local_bisquare(X,y);
    b = hnf_stats_restore_beta(b,yScale,[1 xScale]);
else
    b = local_bisquare(X,y);
end
end

function b = local_bisquare(X,y)
% Compute intercept and slope estimates with the host robustfit when
% available. The Octave fallback applies the default leverage-adjusted Tukey
% bisquare IRLS iteration.
if ~exist('OCTAVE_VERSION','builtin') || exist('robustfit','file') == 2
    b = robustfit(X,y);
    return
end
y = y(:);
X = [ones(size(X,1),1), X];
valid = all(isfinite(X),2) & isfinite(y);
X = X(valid,:);
y = y(valid);
[n,p] = size(X);
if n <= p || rank(X) < p
    error('NeuroFreq:RobustDesign','Robust fit needs a full-rank design and residual degrees of freedom.');
end
[Q,~] = qr(X,0);
adjustment = sqrt(1 - min(.9999,sum(Q.^2,2)));
b = X \ y;
for iter = 1:50
    resid = (y - X*b) ./ adjustment;
    ordered = sort(abs(resid));
    % Removing the p-1 smallest residuals accounts for the fitted columns.
    scale = max(median(ordered(p:end))/.6745, 1e-6 * std(y));
    if scale == 0, return; end
    u = resid ./ (4.685*scale);
    % Square root of the bisquare weight is sufficient for weighted LS.
    weight = max(0,1-u.^2);
    design = X .* weight;
    if rank(design) < p
        error('NeuroFreq:RobustDesign','Bisquare weights leave the estimated design rank deficient.');
    end
    next = design \ (weight .* y);
    converged = all(abs(next-b) <= sqrt(eps) .* max(abs(next),abs(b)));
    b = next;
    if converged, break; end
end
end
