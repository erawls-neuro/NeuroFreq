function [selected,gateway,budget,reason]=nf_compute_choose(config,job)
% NF_COMPUTE_CHOOSE  Rank qualified device libraries by measured host-to-host time.
% Candidate timing includes synchronous result return and routing probes. A
% preferred ID limits eligible providers; all providers must beat CPU at
% comparable tested sizes. Recheck current ABI, visibility and memory at use.
selected=[]; gateway=[]; budget=NaN; reason='No comparable vendor-MEX calibration.';
cal=config.calibration; p=config.policy;
if ~p.useAccelerators || ~nf_compute_permitted(p,job.operation) || ~isequal(nf_resource_value(cal,'schemaVersion',0),2) || ...
        isempty(nf_resource_value(cal,'dispatch',[])) || isempty(nf_resource_value(cal,'gatewayKey','')), return; end
prior=nf_resource_value(config.inventory,'providers',struct([])); scores=inf(size(prior));
for k=1:numel(prior)
    g=prior(k);
    if nf_compute_device_matches(g,p.disabledDevices) || ...
            (~isempty(p.preferredDevice) && ~nf_compute_device_matches(g,p.preferredDevice)), continue; end
    [seconds,hostSeconds]=nf_compute_estimate(cal.dispatch,g.id,job.precision,job.dims,job.operation,job.family);
    if seconds<hostSeconds, scores(k)=seconds; end
end
if ~any(isfinite(scores)), reason='No qualified provider beats CPU at a comparable measured shape.'; return; end
[gateway,key]=nf_vendor_gateway('current');
if isempty(gateway) || ~strcmp(cal.gatewayKey,key), reason='Vendor gateway changed; recalibrate the profile.'; return; end
[host,live]=nf_compute_live(config.liveInventory,gateway,p);
if ~nf_compute_environment_matches(config.inventory,host,cal)
    reason='Host, interpreter, BLAS or thread allocation changed.'; return
end
if any(strcmp(job.operation,{'fft','ifft','fft2','ifft2','hilbert','conv'})) && ...
        ~isequaln(nf_resource_value(cal,'fftContext',[]),nf_resource_fft_context())
    reason='Interpreter FFT planner or thread count changed.'; return
end
if strcmp(job.operation,'hilbert') && ~strcmp(nf_resource_value(cal,'hilbertSource',''),which('hilbert'))
    reason='Analytic-signal reference provider changed.'; return
end
reason='Current provider, library, precision or resource budget did not qualify.';
[~,order]=sort(scores);
for k=order(:)'
    if ~isfinite(scores(k)), break; end
    pos=find(strcmp(prior(k).id,{live.id})); if numel(pos)~=1, continue; end
    g=live(pos);
    if ~g.usable || ~all(ismember(job.requiredOps,g.executionOps)) || ~nf_compute_same_gpu(config.inventory,g) || ...
            (strcmp(job.precision,'double') && ~(g.fp64Known && g.fp64)), continue; end
    % The MEX reads the caller's input buffers. The output mxArray consumes
    % new host RAM. Shared or unclassified devices also consume host RAM for
    % their own buffers. The adapter enforces a ceiling on its device work.
    hostPeak=job.outputBytes;
    if nf_compute_host_staging(g), hostPeak=hostPeak+job.deviceBytes; end
    cap=nf_resource_gpu_capacity(g,host.memory.availableBytes,job.deviceBytes,hostPeak,job.largestBytes,p.memoryFraction);
    if ~strcmp(cap.status,'fits'), continue; end
    budget=cap.deviceBudgetBytes;
    if nf_compute_host_staging(g), budget=min(budget,cap.hostBudgetBytes-job.outputBytes); end
    selected=g; reason='Fastest eligible vendor library for this measured precision and shape.';
    return
end
end
