function params = hnf_specparam_bisquare_ap(powerLog10, mode, cache, varargin)
% HNF_SPECPARAM_BISQUARE_AP Estimate a log-power background using Tukey weights.
%
% params = hnf_specparam_bisquare_ap(powerLog10, mode, cache)
%
% INPUT
% -----
% powerLog10 : One finite log10 power value per positive frequency.
% mode       : 'fixed' fits offset - exponent * log10(f). 'knee' fits
%              offset - log10(knee + f.^exponent), with knee >= 0.
% cache      : Frequency cache returned by hnf_specparam_frequency_cache.
%
% OUTPUT
% ------
% params : Row vector [offset exponent] or [offset knee exponent] in NF's
%          existing convention. The knee parameter has units of Hz^exponent.
%
% METHOD
% ------
% Fixed slopes use NF's coefficient-only robustfit adapter. For a knee,
% update Tukey bisquare weights (tuning constant 4.685) from log10-power
% residuals, using the current Jacobian for leverage. At each iteration
% fit weighted nonlinear least squares and solve its offset analytically.
% The zero-knee power law is an explicit boundary candidate. Fits require
% residual degrees of freedom. No Optimization Toolbox is required.
%
% Select 'arithmetic','standard' (default) or 'arithmetic','robust'.
% Both choices estimate the same statistical model.

if ~isempty(varargin)
    [~,~,guard] = hnf_arithmetic_arguments(varargin,3,0); %#ok<NASGU>
end
y = double(powerLog10(:));
n = numel(y);
if n <= 2 + strcmp(mode,'knee')
    error('NeuroFreq:BisquareDegreesOfFreedom', ...
        'Bisquare background regression needs more frequencies than fitted coefficients.');
end
x = cache.log10Freqs(:);
if strcmp(mode,'fixed')
    params = hnf_robustfit(-x,y).';
    return
end

% Start with unit weights. During each IRLS step downweight large residuals
% on both sides of the background; the peak finder uses the complete data.
logF = cache.logFreqs(:);
weights = ones(n,1);
[params,fitted,kneeFraction] = weighted_knee(logF,x,y,weights,[]);
for iter = 1:50
    % Up to column scaling, the partial derivatives of the predicted log
    % power are 1, knee/(knee+f^exponent), and its complement times log(f).
    % At zero knee use d/d(knee) directly (d/d(log(knee)) vanishes there).
    if params(2) == 0
        logSensitivity = -params(3)*logF;
        kneeColumn = exp(logSensitivity-max(logSensitivity));
    else
        kneeColumn = kneeFraction;
    end
    J = [ones(n,1), kneeColumn, (1-kneeFraction).*x];
    [U,S,~] = svd(J,0);
    singular = diag(S);
    active = singular > max(size(J))*eps(max(singular));
    leverage = min(.9999,sum(U(:,active).^2,2));
    residual = (y-fitted)./sqrt(1-leverage);
    ordered = sort(abs(residual));
    % As in robustfit, discount the smallest p-1 absolute residuals when
    % estimating scale. The floor allows exact clean data plus isolated spikes.
    scale = max(median(ordered(3:end))/.6745, 1e-6*std(y));
    if scale == 0, return; end
    u = min(1,abs(residual)./scale./4.685);
    weights = (1-u.^2).^2;
    if nnz(weights) < 3
        error('NeuroFreq:BisquareDesign','Too few positive bisquare weights for a knee fit.');
    end
    previous = fitted;
    [params,fitted,kneeFraction] = weighted_knee(logF,x,y,weights,params);
    if max(abs(fitted-previous)) <= 1e-8*max(1,max(abs(fitted)))
        return
    end
end
warning('NeuroFreq:BisquareConvergence','Bisquare knee fit reached the 50-iteration limit.');
end

function [params,fitted,fraction] = weighted_knee(logF,x,y,w,previous)
% Compare the nested pure power law (knee = 0) to a positive-knee solution.
% Optimize log(knee) and the exponent. Profiling out the offset removes a
% weakly constrained dimension, particularly when the observed bend is small.
D = [ones(size(y)), -x];
beta = hnf_robols(D,y,struct('weights',w));
fitted = D*beta;
params = [beta(1), 0, beta(2)];
fraction = zeros(size(y));
w = w/sum(w);
baseLoss = sum(w.*(y-fitted).^2);

% Initialize the first bend in the measured band. Subsequent weighted fits
% start at the previous knee when it is positive.
start = [median(logF)*beta(2), beta(2)];
if ~isempty(previous) && previous(2) > 0
    start = [log(previous(2)), previous(3)];
end
search = optimset('Display','off','TolX',1e-9,'TolFun',1e-12,'MaxIter',1000);
shape = fminsearch(@(p) knee_objective(p,logF,y,w),start,search);
[loss,offset,curve] = knee_objective(shape,logF,y,w);
if loss < baseLoss
    knee = exp(shape(1));
    if knee > 0 && isfinite(knee)
        params = [offset, knee, shape(2)];
        fitted = curve;
        % Compute the logistic ratio without overflow in the upper tail.
        gap = shape(1)-shape(2)*logF;
        tail = exp(-abs(gap));
        fraction = tail./(1+tail);
        high = gap >= 0;
        fraction(high) = 1./(1+tail(high));
    end
end
end

function [loss,offset,curve] = knee_objective(shape,logF,y,w)
% Compute log10(knee + f.^exponent) directly to keep simplex trials on the
% log-power scale. The finite minimum returned to NF is in physical units.
logKnee = shape(1);
logPower = shape(2)*logF;
logSum = (max(logKnee,logPower) + log1p(exp(-abs(logKnee-logPower))))/log(10);
offset = sum(w.*(y+logSum));
curve = offset-logSum;
loss = sum(w.*(y-curve).^2);
if ~isfinite(loss) || logKnee > log(realmax), loss = Inf; end
end
