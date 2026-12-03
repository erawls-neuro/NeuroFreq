function cap=nf_resource_gpu_capacity(g,hostFree,devicePeak,hostPeak,largest,fraction)
% NF_RESOURCE_GPU_CAPACITY  Check live device and host allocation ceilings.
% devicePeak counts the simultaneous bytes charged to the device. hostPeak
% counts bytes charged to host RAM, including device memory when the pool
% is shared. Use [] when a device-only estimate needs no host allocation.
% largest is the largest single device buffer. The caller supplies all peaks
% in bytes and a policy fraction in (0,1]. This query allocates no arrays.
%
% freeBytes is the reported free device memory. Metal can additionally
% report a recommended working-set allowance. Use the smaller available
% ceiling when both exist. Total VRAM alone is an upper bound and cannot
% establish that a job fits. budgetBytes combines pools only when shared.
free=bytes_or_unknown(nf_resource_value(g,'freeBytes',NaN)); total=bytes_or_unknown(nf_resource_value(g,'totalBytes',NaN));
recommended=bytes_or_unknown(nf_resource_value(g,'recommendedAvailableBytes',NaN));
limit=bytes_or_unknown(nf_resource_value(g,'maxAllocationBytes',NaN));
backend=nf_resource_value(g,'backend','');
shared=~strcmpi(nf_resource_value(g,'memoryDomain','unknown'),'device');
allowance=free;
if any(strcmpi(backend,{'mps','metal','clfft','clblast'})) && isfinite(recommended)
    if isfinite(allowance), allowance=min(allowance,recommended); else, allowance=recommended; end
end
if isfinite(allowance) && isfinite(total), allowance=min(allowance,total); end
deviceBudget=floor(allowance*fraction);
hostBudget=floor(bytes_or_unknown(hostFree)*fraction);
budget=deviceBudget;
if shared
    % A shared allocation is bounded independently by both the host and the
    % device. An unknown ceiling keeps the combined budget unknown.
    if isfinite(deviceBudget) && isfinite(hostBudget), budget=min(deviceBudget,hostBudget);
    else, budget=NaN; end
end
cap=struct('status','unknown','reason','','freeBytes',free,'totalBytes',total, ...
    'recommendedAvailableBytes',recommended,'maxAllocationBytes',limit, ...
    'budgetBytes',budget,'deviceBudgetBytes',deviceBudget,'hostBudgetBytes',hostBudget);
% OpenCL/Metal expose a per-buffer API ceiling. CUDA/HIP device allocation
% can still fail below the measured free-memory budget and is retried on CPU.
requiresLimit=any(strcmpi(backend,{'opencl','metal','clblast','clfft','mps'}));
if largest>limit
    cap.status='too-large'; cap.reason='The largest device allocation exceeds its single-buffer limit.';
elseif devicePeak>deviceBudget || devicePeak>total*fraction
    cap.status='too-large'; cap.reason='Device allocations exceed a reported device ceiling.';
elseif ~isempty(hostPeak) && hostPeak>hostBudget
    cap.status='too-large'; cap.reason='Host allocations exceed the available RAM budget.';
elseif ~isfinite(deviceBudget) || (~isempty(hostPeak) && ~isfinite(hostBudget))
    cap.reason='Live headroom is unknown for a required memory pool.';
elseif requiresLimit && ~isfinite(limit)
    cap.reason='The maximum single device allocation is unknown.';
else
    cap.status='fits'; cap.reason='The declared allocations fit the reported memory ceilings.';
end
end

function bytes=bytes_or_unknown(bytes)
% Device records from older workers may use missing fields, empty JSON null,
% or NaN for unknown measurements. A reported zero is an actual ceiling.
if ~isnumeric(bytes) || ~isreal(bytes) || ~isscalar(bytes) || ~isfinite(bytes) || bytes<0
    bytes=NaN;
else
    bytes=double(bytes);
end
end
