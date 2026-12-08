function z = hnf_stats_zfromp(p,varargin)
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
        % At subnormal probabilities ERFCINV can return a finite but
        % inaccurate seed. Start those quantiles directly from log(p).
        restart = p(tail) < realmin(class(p)) | ~isfinite(x);
        x(restart) = sqrt(-2*logP(restart));
        % Three Newton steps recover double precision from the asymptotic
        % seed at subnormal p; ordinary small tails need one refinement.
        for k = 1:(1+2*any(restart(:)))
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
