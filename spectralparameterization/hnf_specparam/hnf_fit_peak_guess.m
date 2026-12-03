function [peakParams, usedBounds] = hnf_fit_peak_guess(guess, freqs, flatSpec, guessWeight, widthLimits, useOptimizationToolbox, varargin)
% HNF_FIT_PEAK_GUESS Jointly optimize a set of candidate spectral peaks.
%
% Each guess row is [center Hz,height in log10 power,width Hz]. widthLimits
% controls admissible widths. Return the fitted peak rows and whether a
% bounded solver was used. A worker can receive a client-approved kernel
% path.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,6,2); %#ok<NASGU>
[peakType, approvedPeakKernel] = args{:};
if inputCount < 7, peakType = 'gaussian'; end
if isempty(guessWeight), guessWeight = 'weak'; end
usedBounds = false;
if isempty(guess)
    peakParams = zeros(0, 3);
    return
end

% Choose the objective once per fit. Solver callbacks can run thousands of
% times. Native and MATLAB paths use the same guesses, penalties and solver.
if inputCount >= 8 && ischar(approvedPeakKernel)
    % Workers inherit a client-approved binary path through the fit options.
    nativeAvailable = hnf_mex_available('hnf_peak_objective_mex',approvedPeakKernel);
else
    nativeAvailable = hnf_mex_available('hnf_peak_objective_mex');
end
useNative = hnf_arithmetic_enabled() && nativeAvailable && ...
    isa(guess,'double') && isa(freqs,'double') && isa(flatSpec,'double') && ...
    isreal(guess) && isreal(freqs) && isreal(flatSpec) && ...
    ~issparse(guess) && ~issparse(freqs) && ~issparse(flatSpec);
if useNative
    shape = double(strcmp(peakType,'cauchy'));
    penalty = 1e2 * strcmp(guessWeight,'weak') + 1e7 * strcmp(guessWeight,'strong');
    % A stale or foreign binary can be discoverable but fail to load. Probe
    % before choosing the solver so fmincon can still use MATLAB gradients.
    try
        initialError = hnf_peak_objective_mex(guess, freqs, flatSpec, guess, penalty, shape); %#ok<NASGU>
    catch err
        if ~hnf_mex_load_error(err), rethrow(err); end
        useNative = false;
    end
end
if useNative
    freeObjective = @(p) hnf_peak_objective_mex(p,freqs,flatSpec,guess,penalty,shape);
else
    freeObjective = @(p) hnf_error_model(p,freqs,flatSpec,guess,guessWeight,peakType);
end

if useOptimizationToolbox == 1
    canUseFmincon = specparam_has_fmincon_local();
    fallbackOptions = specparam_requested_fallback_options_local();

    octaveRuntime = exist('OCTAVE_VERSION','builtin') ~= 0;
    if canUseFmincon || octaveRuntime
        lowerBounds = [guess(:, 1) - guess(:, 3) .* 2, ...
            zeros(size(guess(:, 2))), ...
            ones(size(guess(:, 3))) .* widthLimits(1)];
        upperBounds = [guess(:, 1) + guess(:, 3) .* 2, ...
            inf(size(guess(:, 2))), ...
            ones(size(guess(:, 3))) .* widthLimits(2)];

        if useNative
            objective = @(params) hnf_peak_objective_mex(params, freqs, flatSpec, [], 0, shape);
        else
            objective = @(params) hnf_error_model_constr(params, freqs, flatSpec, peakType);
        end
        if canUseFmincon
            try
                [peakParams,~,exitFlag] = fmincon(objective, guess(:), ...
                    [], [], [], [], lowerBounds(:), upperBounds(:), [], ...
                    specparam_constrained_options_local());
                usedBounds = ~octaveRuntime || (exitFlag > 0 && all(isfinite(peakParams)) && ...
                    all(peakParams >= lowerBounds(:)-1e-7) && all(peakParams <= upperBounds(:)+1e-7));
            catch
                if ~octaveRuntime
                    peakParams = fminsearch(freeObjective, guess, fallbackOptions);
                end
            end
        end
        if octaveRuntime && ~usedBounds
            % Core Octave also supplies a constrained solver. Keep the
            % same peak SSE and bounds when the optim package is absent.
            peakParams = octave_peak_sqp(objective,guess(:),lowerBounds(:),upperBounds(:));
            usedBounds = true;
        end
    else
        peakParams = fminsearch(freeObjective, guess, fallbackOptions);
    end
else
    unconstrainedOptions = specparam_unconstrained_options_local();
    peakParams = fminsearch(freeObjective, guess, unconstrainedOptions);
end

peakParams = reshape(peakParams, [], 3);
% Both densities depend on scale squared, so a scale always denotes a magnitude.
peakParams(:,3) = abs(peakParams(:,3));

end

function available = specparam_has_fmincon_local()
% Check whether the constrained solver resolves on this runtime. MATLAB
% requires an available Optimization Toolbox license. In Octave the supplied
% optim package can implement fmincon.

% Paths and toolbox licenses may change between calls in one session.
available = exist('fmincon', 'file') == 2 && ...
    (exist('OCTAVE_VERSION','builtin') || license('test','Optimization_Toolbox'));
end

function p = octave_peak_sqp(objective,p,lb,ub)
% Eliminate parameters fixed by equal bounds (e.g., a prescribed width).
%
% Fit free parameters in Octave's SQP solver and reassemble the full vector,
% including equal-bound parameters. Verify solver status, finite objective
% and feasibility before returning.
free = lb < ub;
p(~free) = lb(~free);
if ~any(free), return; end
% Express only finite bounds as linear inequalities. Octave 9 sqp's
% lb/ub interface mishandles mixed finite and infinite upper bounds.
lower = lb(free);
upper = ub(free);
eyeFree = eye(nnz(free));
A = [eyeFree(isfinite(lower),:); -eyeFree(isfinite(upper),:)];
b = [lower(isfinite(lower)); -upper(isfinite(upper))];
constraints = {@(x) A*x-b,@(x) A};
[x,value,info] = sqp(p(free),{@value_at,@gradient_at},[],constraints, ...
    [],[],3000,1e-7);
if ~any(info==[101 104]) || ~isfinite(value) || any(~isfinite(x)) || ...
        any(x < lb(free)-1e-7) || any(x > ub(free)+1e-7)
    error('NeuroFreq:OctavePeakFit','Bounded Octave peak fit failed (sqp status %d).',info);
end
p(free) = min(ub(free),max(lb(free),x));

    function value = value_at(x)
    % Embed the free SQP coordinates in the full peak parameter vector so
    % objective evaluations retain fixed widths and centers.
        trial = p;
        trial(free) = x;
        value = objective(trial);
    end
    function gradient = gradient_at(x)
    % Evaluate the objective on the full trial vector, then return the gradient
    % entries for SQP's free coordinates only.
        trial = p;
        trial(free) = x;
        [~,g] = objective(trial);
        gradient = g(free);
    end
end

function options = specparam_constrained_options_local()
% Cache optimizer options for fmincon. The analytic objective gradient is
% enabled, with the historical 3000-evaluation stopping budget.

persistent cachedOptions

if isempty(cachedOptions)
    cachedOptions = optimset('Display', 'off', 'TolX', 1e-3, ...
        'TolFun', 1e-5, 'MaxFunEvals', 3000, 'MaxIter', 3000, ...
        'GradObj', 'on');
end

options = cachedOptions;

end

function options = specparam_requested_fallback_options_local()
% Cache derivative-free options for the fallback after bounded fitting was
% requested. Its stopping budget matches the requested constrained path.

persistent cachedOptions

if isempty(cachedOptions)
    cachedOptions = optimset('Display', 'off', 'TolX', 1e-3, ...
        'TolFun', 1e-5, 'MaxFunEvals', 3000, 'MaxIter', 3000);
end

options = cachedOptions;

end

function options = specparam_unconstrained_options_local()
% Cache the explicit unconstrained fminsearch settings, including its
% tighter parameter tolerance and 5000-evaluation budget.

persistent cachedOptions

if isempty(cachedOptions)
    cachedOptions = optimset('Display', 'off', 'TolX', 1e-4, ...
        'TolFun', 1e-5, 'MaxFunEvals', 5000, 'MaxIter', 5000);
end

options = cachedOptions;

end
