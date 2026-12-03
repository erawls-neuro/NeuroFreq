function result = nf_resource_fit(config, id, dimensions, precision, varargin)
% NF_RESOURCE_FIT  Budget a proposed matrix before allocating any elements.
% r = nf_resource_fit(c, gpuId, [64 64 512 200], 'double', 'Copies',2);
% r.status is 'fits', 'too-large', 'unknown', 'not-visible', or 'disabled'.
% Copies are simultaneously live arrays of identical shape and class.
% Include simultaneous host and device buffers in Copies or WorkspaceBytes
% when their allocations draw from the same physical memory pool.
% WorkspaceBytes is the sum of additional temporary storage; by default it
% counts as one allocation. Set LargestWorkspaceBytes for multiple buffers.
% A fit is a snapshot with policy headroom, not a reservation. For placement,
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
    [~,r.memory]=nf_resource_host();
    if ~strcmp(id,'cpu'), [r.gpus,~,r.notes]=nf_resource_gpus('probe',config.policy); end
else
    source='supplied snapshot';
end
result=struct('id',id,'status','unknown','source',source,'matrixBytes',bytes, ...
    'peakBytes',peak,'largestAllocationBytes',largest,'availableBytes',NaN, ...
    'totalBytes',NaN,'maxAllocationBytes',NaN,'budgetBytes',NaN,'reason','');
fraction=config.policy.memoryFraction;
if ~(isnumeric(fraction)&&isscalar(fraction)&&isreal(fraction)&&fraction>0&&fraction<=1)
    error('NeuroFreq:ResourcePolicy','Invalid memoryFraction.');
end
if any(strcmp(id,config.policy.disabledDevices))
    result.status='disabled'; result.reason='Device disabled in the local policy.'; return
end
if strcmp(id,'cpu')
    result.availableBytes=r.memory.availableBytes; result.totalBytes=r.memory.totalBytes;
    requiresLimit=false;
else
    idx=[]; if ~isempty(r.gpus), idx=find(strcmp({r.gpus.id},id)); end
    if numel(idx)~=1
        result.status='not-visible'; result.reason='Device ID is absent or ambiguous in this scope.'; return
    end
    g=r.gpus(idx);
    result.availableBytes=g.freeBytes; result.totalBytes=g.totalBytes;
    result.maxAllocationBytes=g.maxAllocationBytes;
    requiresLimit=strcmpi(g.backend,'opencl');
    if isfield(g,'memoryDomain') && any(strcmpi(g.memoryDomain,{'shared','unified'}))
        % Both ceilings apply to UMA buffers. A host-level free RAM figure
        % cannot establish the driver's available capacity (or vice versa).
        hostFree=NaN; if isfield(r,'memory'), hostFree=r.memory.availableBytes; end
        if isfinite(hostFree) && hostFree>=0 && isfinite(result.availableBytes) && result.availableBytes>=0
            result.availableBytes=min(result.availableBytes,hostFree);
        elseif isfinite(hostFree) && hostFree>=0 && peak>floor(hostFree*fraction)
            result.status='too-large'; result.budgetBytes=floor(hostFree*fraction);
            result.reason='Peak exceeds the host share of this unified memory pool.'; return
        elseif isfinite(result.availableBytes) && result.availableBytes>=0 && peak>floor(result.availableBytes*fraction)
            result.status='too-large'; result.budgetBytes=floor(result.availableBytes*fraction);
            result.reason='Peak exceeds the device share of this unified memory pool.'; return
        else
            result.availableBytes=NaN;
        end
    end
end
if isfinite(result.availableBytes) && result.availableBytes>=0, result.budgetBytes=floor(fraction*result.availableBytes); end
if largest>result.maxAllocationBytes || peak>result.totalBytes*fraction || peak>result.budgetBytes
    result.status='too-large'; result.reason='An allocation or the total peak exceeds a known memory limit.';
elseif ~isfinite(result.budgetBytes) || (requiresLimit && ~isfinite(result.maxAllocationBytes))
    result.reason='Live headroom or the maximum single allocation is unknown.';
else
    result.status='fits'; result.reason='The declared peak and largest buffer fit the observed budget.';
end
end

function yes=integer_scalar(x)
% Accept exactly representable nonnegative element counts, including zero for empty
% dimensions or a zero-byte workspace.
yes=isnumeric(x)&&isscalar(x)&&isreal(x)&&isfinite(x)&&x>=0&&uint64(x)<=uint64(flintmax)&&x==fix(x);
end
