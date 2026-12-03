function z = hnf_stats_zfromp(p,varargin)
% Convert two-sided p-values to unsigned normal-equivalent scores. Robust
% arithmetic evaluates the tail directly, including subnormal probabilities;
% standard arithmetic evaluates the one-minus-tail quantile.
% Unsigned normal quantile corresponding to a two-sided probability.
[varargin, arithmeticGuard, useRobust] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
if ~isempty(varargin), error('NeuroFreq:UnknownOption','Unexpected trailing arguments.'); end
if useRobust
    z = sqrt(2) .* erfcinv(p);
    % Refine the tiny-tail approximation in the log domain. erfcx avoids
    % the underflow of erfc and its derivative at large quantiles.
    tail = p>0 & p<sqrt(eps);
    if any(tail(:))
        x = z(tail);
        logP = log(p(tail));
        failed = ~isfinite(x);
        x(failed) = sqrt(-2*logP(failed));
        % A single correction suffices for a finite erfcinv approximation;
        % the asymptotic start needs three at the last subnormal values.
        for k = 1:(1+2*any(failed(:)))
            scaled = erfcx(x/sqrt(2));
            x = x + (log(scaled)-x.^2/2-logP).*scaled*sqrt(pi/2);
        end
        z(tail) = x;
    end
elseif exist('norminv','file')
    z = norminv(1 - p/2);
else
    z = sqrt(2) .* erfinv(2*(1 - p/2)-1);
end
end
