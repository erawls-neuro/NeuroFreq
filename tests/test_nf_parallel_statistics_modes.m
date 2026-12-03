function test_nf_parallel_statistics_modes()
% Requires MATLAB Parallel Computing Toolbox. Worker defaults are set to
% the opposite of each public request, exposing a missing mode transfer.
% All possible 2+2 label allocations have known one-voxel Welch/TFCE nulls.
%
% Exercise propagation of arithmetic selection across a MATLAB worker pool and restore
% each worker's pre-test state on exit.
if exist('OCTAVE_VERSION','builtin') || isempty(ver('parallel')) || ...
        ~license('test','Distrib_Computing_Toolbox')
    return
end
pool = gcp('nocreate');
if isempty(pool)
    pool = parpool('Processes',2);
    closeOwnedPool = onCleanup(@() delete(pool)); %#ok<NASGU>
end
exercise_workers(pool);
end

function exercise_workers(pool)
% Snapshot the RNG and arithmetic mode ON EACH worker before its first
% mutation. Constant's destructor restores that worker's own snapshot,
% including if an assertion or a worker call throws.
%
% Evaluate parallel permutation fixtures under controlled worker defaults to check
% that the initiating arithmetic scope reaches the workers.
state = parallel.pool.Constant(@save_worker,@restore_worker);
restoreWorkers = onCleanup(@() delete(state)); %#ok<NASGU>
clientRng = rng;
restoreClientRng = onCleanup(@() rng(clientRng)); %#ok<NASGU>

x = [0;1;3;7];
groups = nchoosek(1:4,2);
nullReference = zeros(size(groups,1),1);
% One voxel, E=.66 and H=2. EPT integrates at 50 equal-width midpoints.
midpointIntegral = sum((((1:50)-0.5)/50).^2)/50;
for k = 1:size(groups,1)
    a = x(groups(k,:));
    b = x(setdiff(1:4,groups(k,:)));
    t = (mean(a)-mean(b))/hypot(std(a)/sqrt(2),std(b)/sqrt(2));
    nullReference(k) = abs(t)^3 * midpointIntegral;
end
tObserved = (mean(x(1:2))-mean(x(3:4)))/hypot(std(x(1:2))/sqrt(2),std(x(3:4))/sqrt(2));
draws = 12;
for robust = [false true]
    % Force initialization of the snapshot on every worker *before* setting
    % its ambient mode. No assumption about scheduling or RNG streams.
    future = parfevalOnAll(pool,@set_worker_default,0,state,~robust);
    fetchOutputs(future);
    if robust
        data = x*1e-220;
        mode = 'robust';
    else
        data = x*1e220;
        mode = 'standard';
    end
    result = nf_indsamples_TFCE(data(1:2),data(3:4),[],[],[],draws,1,'arithmetic',mode);
    details = hnf_ept_TFCE_indsamples_par(data(1:2),data(3:4),[], ...
        'flag_ft',1,'nperm',draws,'arithmetic',mode);
    if robust
        % Underflow makes every standard group variance zero on this data.
        % Every robust worker draw must be one of the three finite |t|s.
        assert(abs(result.tstat-tObserved)<1e-12);
        for k=1:draws
            assert(min(abs(details.maxTFCE(k)-nullReference))<1e-11);
        end
    else
        % Every standard group variance overflows, giving t=0. Every
        % opposite-mode draw would instead give a strictly positive maximum.
        assert(result.tstat==0 && result.p_vals==1);
        assert(isequal(details.maxTFCE,zeros(draws,1)));
    end
end
end

function saved = save_worker()
% Snapshot the RNG and arithmetic mode on the worker where the parallel.pool.Constant
% is initialized.
saved.rng = rng;
saved.mode = hnf_arithmetic_enabled();
end

function set_worker_default(state,mode)
% Force creation of the worker-local snapshot before changing that worker's arithmetic
% mode.
saved = state.Value; %#ok<NASGU> % Initialize on this worker before changing it.
hnf_arithmetic_enabled(mode);
end

function restore_worker(saved)
% Restore the saved worker RNG and arithmetic preference when the worker-local fixture
% is released.
rng(saved.rng);
hnf_arithmetic_enabled(saved.mode);
end
