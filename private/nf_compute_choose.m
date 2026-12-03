function [selected,worker,reason]=nf_compute_choose(config,job)
% NF_COMPUTE_CHOOSE  Find a measured external provider for one dense host job.
% Across eligible backends, compare end-to-end worker timings with host CPU
% timings for the same precision, layout family and operation. Interpolate
% only inside the measured range. A configured preference can opt in to a
% slower/unmeasured size, after its kernel has passed a matching fixture.
% Recheck allocation visibility, host identity, worker/driver fingerprints,
% and current memory budgets immediately before invoking an external device.
selected=[]; worker=''; reason='No matching end-to-end calibration.';
cal=config.calibration; p=config.policy;
if ~p.useAccelerators || isempty(cal.dispatch) || isempty(cal.workerKey) || ~strcmp(cal.worker,p.worker), return; end
rows=cal.dispatch;
valid=strcmp({rows.operation},job.operation) & strcmp({rows.precision},job.precision) & ...
    strcmp({rows.family},job.family) & [rows.complex]==job.complex;
rows=rows(valid);
if isempty(rows), return; end
ids=unique({rows.id}); scores=inf(size(ids));
for i=1:numel(ids)
    id=ids{i};
    if any(strcmp(id,p.disabledDevices)) || (~isempty(p.preferredDevice) && ~strcmp(id,p.preferredDevice)), continue; end
    hit=rows(strcmp({rows.id},id));
    if any(~[hit.correct]), continue; end
    [sizes,idx]=unique([hit.work]); gpu=[hit(idx).seconds]; cpu=[hit(idx).cpuSeconds];
    if any(~isfinite([cpu gpu])) || any([cpu gpu]<=0), continue; end
    if ~isempty(p.preferredDevice)
        scores(i)=min(gpu);
    elseif numel(sizes)==1 && job.work==sizes(1)
        if gpu<cpu, scores(i)=gpu; end
    elseif numel(sizes)>1 && job.work>=sizes(1) && job.work<=sizes(end)
        estimate=interp1(sizes,gpu,job.work);
        if estimate<interp1(sizes,cpu,job.work), scores(i)=estimate; end
    end
end
if ~any(isfinite(scores)), reason='No measured end-to-end advantage or matching preference.'; return; end
[host.cpu,host.memory,host.host]=nf_resource_host();
if ~nf_compute_environment_matches(config.inventory,host,cal)
    reason='Host, interpreter, BLAS or thread allocation changed.'; return
end
[devices,~,~,~,worker]=nf_resource_gpus('probe',p);
if isempty(devices) || isempty(worker) || ~strcmp(nf_resource_worker_key(worker),cal.workerKey)
    reason='Worker or visible allocation changed.'; return
end
[~,priority]=sort(scores);
reason='Current device identity, capabilities or memory budget could not qualify.';
for i=priority
    if ~isfinite(scores(i)), break; end
    matches=find(strcmp(ids{i},{devices.id}));
    if numel(matches)~=1, continue; end
    g=devices(matches);
    if ~g.usable || ~nf_compute_same_gpu(config.inventory,g) || ~any(strcmp(job.operation,g.executionOps)), continue; end
    if strcmp(job.operation,'gemm') && strcmp(job.precision,'double') && ~(g.fp64Known && g.fp64), continue; end
    budget=g.freeBytes;
    % Metal publishes a per-process working-set recommendation. It is an
    % allocation budget, distinct from measured free device memory.
    if strcmpi(g.backend,'metal') && isfinite(g.recommendedAvailableBytes)
        if isfinite(budget), budget=min(budget,g.recommendedAvailableBytes); else, budget=g.recommendedAvailableBytes; end
    end
    if ~isfinite(g.maxAllocationBytes) || job.largestBytes>g.maxAllocationBytes || ...
            ~isfinite(budget) || job.deviceBytes>budget*p.memoryFraction, continue; end
    % Live free host memory already excludes the caller's existing inputs.
    % Allow for staging/output in interpreter and worker, complex packing,
    % and shared/unclassified physical GPU memory on unified devices.
    hostPeak=2*job.deviceBytes + job.complex*min(job.largestBytes,4*2^20);
    if ~strcmpi(g.memoryDomain,'device'), hostPeak=hostPeak+job.deviceBytes; end
    if ~isfinite(host.memory.availableBytes) || hostPeak>host.memory.availableBytes*p.memoryFraction, continue; end
    selected=g;
    if ~isempty(p.preferredDevice), reason='User-preferred qualified external provider.';
    else, reason='Fastest qualified end-to-end estimate for this layout and size.'; end
    return
end
end
