function result = nf_resource_fit(config, id, dimensions, precision, varargin)
% NF_RESOURCE_FIT  Budget a proposed matrix before allocating any elements.
% r = nf_resource_fit(c, gpuId, [64 64 512 200], 'double', 'Copies',2);
% r.status is 'fits', 'too-large', 'unknown', 'not-visible', or 'disabled'.
% Copies are simultaneously live arrays of identical shape and class.
% Include simultaneous host and device buffers in Copies or WorkspaceBytes
% when their allocations draw from the same physical memory pool.
% WorkspaceBytes is the sum of additional temporary storage; by default it
% counts as one allocation. Set LargestWorkspaceBytes for multiple buffers.
% For a GPU, availableBytes reports free device bytes. recommendedAvailableBytes
% separately reports the Metal working-set allowance. deviceBudgetBytes and
% hostBudgetBytes show the policy ceilings; budgetBytes combines them on shared
% memory devices. A fit is a snapshot rather than a reservation. For placement,
% nf_resource_select also checks arithmetic, timing evidence and host staging.
%
% Pass matrix dimensions as element counts. Include simultaneously resident copies and
% operation-specific workspace in the request. A positive fit is conditional on the
% observed budget and can change before allocation.
p=inputParser;
addParameter(p,'Copies',1);
addParameter(p,'Complex',false);
addParameter(p,'WorkspaceBytes',0);
addParameter(p,'LargestWorkspaceBytes',[]);
addParameter(p,'LiveInventory',[]);
parse(p,varargin{:}); o=p.Results;
id=char(id); precision=char(precision);
if ~isnumeric(dimensions) || ~isreal(dimensions) || isempty(dimensions) || ~isvector(dimensions) || ...
        any(~isfinite(dimensions(:)) | dimensions(:)<0 | dimensions(:)~=fix(dimensions(:)))
    error('NeuroFreq:ResourceDimensions','Supply nonnegative integer matrix dimensions.');
end
types={'double','single','int64','uint64','int32','uint32','int16','uint16','int8','uint8','logical'};
width=[8 4 8 8 4 4 2 2 1 1 1]; k=find(strcmp(precision,types),1);
if isempty(k), error('NeuroFreq:ResourcePrecision','Unknown storage class %s.',precision); end
if ~(isscalar(o.Complex) && (islogical(o.Complex) || isnumeric(o.Complex)) && any(o.Complex==[0 1])) || ...
        ~integer_scalar(o.Copies) || o.Copies<1 || ~integer_scalar(o.WorkspaceBytes)
    error('NeuroFreq:ResourceBudget','Invalid Complex, Copies or WorkspaceBytes.');
end
if isempty(o.LargestWorkspaceBytes), o.LargestWorkspaceBytes=o.WorkspaceBytes; end
if ~integer_scalar(o.LargestWorkspaceBytes) || o.LargestWorkspaceBytes>o.WorkspaceBytes || ...
        (o.WorkspaceBytes>0 && o.LargestWorkspaceBytes==0)
    error('NeuroFreq:ResourceBudget','LargestWorkspaceBytes must be in the total workspace budget.');
end
% Integer arithmetic avoids rounding a request for flintmax+1 bytes DOWN to
% flintmax. uint64 saturation also exceeds our smaller exact-double ceiling.
limit=uint64(flintmax); dims=uint64(dimensions(:));
if any(dims>limit)
    error('NeuroFreq:ResourceBudget','A matrix dimension exceeds exact integer representation.');
end
arrayBytes=uint64(width(k)*(1+double(o.Complex)));
if any(dims==0)
    arrayBytes=uint64(0);
else
    for j=1:numel(dims), arrayBytes=arrayBytes*dims(j); end
end
peakBytes=arrayBytes*uint64(o.Copies)+uint64(o.WorkspaceBytes);
if peakBytes>limit
    error('NeuroFreq:ResourceBudget','Requested byte count exceeds exact integer representation.');
end
bytes=double(arrayBytes); peak=double(peakBytes);
largest=max(bytes,double(o.LargestWorkspaceBytes));
r=o.LiveInventory;
if isempty(r)
    source='live probe';
else
    source='supplied snapshot';
end
result=struct('id',id,'status','unknown','source',source,'matrixBytes',bytes, ...
    'peakBytes',peak,'largestAllocationBytes',largest,'availableBytes',NaN, ...
    'totalBytes',NaN,'maxAllocationBytes',NaN,'recommendedAvailableBytes',NaN, ...
    'deviceBudgetBytes',NaN,'hostBudgetBytes',NaN,'budgetBytes',NaN,'reason','');
fraction=config.policy.memoryFraction;
if ~(isnumeric(fraction)&&isscalar(fraction)&&isreal(fraction)&&fraction>0&&fraction<=1)
    error('NeuroFreq:ResourcePolicy','Invalid memoryFraction.');
end
disabled=config.policy.disabledDevices;
if ~strcmp(id,'cpu') && ~nf_resource_value(config.policy,'useAccelerators',true)
    result.status='disabled'; result.reason='Accelerator use is disabled in the local machine configuration.'; return
end
if any(strcmp(id,disabled))
    result.status='disabled'; result.reason='Device disabled in the local policy.'; return
end
if isempty(r)
    [~,r.memory]=nf_resource_host();
    if ~strcmp(id,'cpu'), [r.gpus,~,~,~,~,~,r.providers]=nf_resource_gpus('probe',config.policy); end
end
if strcmp(id,'cpu')
    result.availableBytes=r.memory.availableBytes; result.totalBytes=r.memory.totalBytes;
    result.hostBudgetBytes=floor(result.availableBytes*fraction);
    result.budgetBytes=result.hostBudgetBytes;
    if peak>result.budgetBytes || peak>result.totalBytes*fraction
        result.status='too-large'; result.reason='The requested allocations exceed a reported host limit.';
    elseif isfinite(result.budgetBytes)
        result.status='fits'; result.reason='The declared peak fits the available RAM budget.';
    else
        result.reason='Live host headroom is unknown.';
    end
    return
end
% A physical card and its vendor-library routes may report different ceilings.
% Use the caller's exact endpoint when supplied, including its API buffer limit.
devices=nf_resource_value(r,'providers',struct([]));
if isempty(devices) || ~any(strcmp({devices.id},id)), devices=r.gpus; end
idx=[]; if ~isempty(devices), idx=find(strcmp({devices.id},id)); end
if numel(idx)~=1
    result.status='not-visible'; result.reason='Device or provider ID is absent or ambiguous in this scope.'; return
end
g=devices(idx);
if nf_compute_device_matches(g,disabled)
    result.status='disabled'; result.reason='Device disabled in the local policy.'; return
end
hostPeak=[];
if nf_compute_host_staging(g), hostPeak=peak; end
host=nf_resource_value(r,'memory',struct());
cap=nf_resource_gpu_capacity(g,nf_resource_value(host,'availableBytes',NaN),peak,hostPeak,largest,fraction);
result.availableBytes=cap.freeBytes;
fields={'status','reason','totalBytes','recommendedAvailableBytes','maxAllocationBytes','budgetBytes','deviceBudgetBytes','hostBudgetBytes'};
for i=1:numel(fields), result.(fields{i})=cap.(fields{i}); end
end

function yes=integer_scalar(x)
% Accept exactly representable nonnegative element counts, including zero for empty
% dimensions or a zero-byte workspace.
yes=isnumeric(x)&&isscalar(x)&&isreal(x)&&isfinite(x)&&x>=0&&uint64(x)<=uint64(flintmax)&&x==fix(x);
end
