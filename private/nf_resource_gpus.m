function [physical,measurements,notes,complete,gatewayKey,restricted,providers]=nf_resource_gpus(action,policy)
% NF_RESOURCE_GPUS  Enumerate the physical node and its callable vendor endpoints.
% Physical boards are counted once for scheduling. The seventh output retains
% each matching math library for profiling and dispatch. Its library string
% identifies the provider version and gatewayKey identifies the authorized
% compiled adapter. Management-only discovery cannot authorize a computation.
% First-use measurements are performed by nf_compute_calibrate on real MEX calls.
if ~isequal(action,'probe'), error('NeuroFreq:ResourceGPUAction','Expected probe.'); end
if nargin<2, policy=struct(); end
blank=nf_resource_gpu_record(); rows=blank([]); managed=blank([]); notes={};
measurements=struct([]); gatewayKey=''; whole=false;
restricted=allocation_limited();
if ~isfield(policy,'useAccelerators') || policy.useAccelerators
    try
        [gateway,gatewayKey]=nf_vendor_gateway('current');
        if ~isempty(gateway)
            [rows,errors]=gateway('probe');
            notes=[notes errors(:).'];
        end
    catch err
        rows=blank([]); gatewayKey=''; notes{end+1}=['Vendor MEX probe unavailable: ' err.message];
    end
end
if restricted
    % The gateway filters hardware using its current driver/scheduler view.
    % Only already-authorized NVIDIA UUIDs can be passed to management tools
    % inside an allocation. Broad PCI, nvidia-smi and OS display scans might
    % expose cards outside the allocation on a multi-tenant machine.
    notes{end+1}='Restricted GPU visibility. Whole-node scheduler inventory is unavailable.';
    targets={};
    if ~isempty(rows) && isfield(rows,'uuid') && isfield(rows,'vendor')
        for i=1:numel(rows)
            if isempty(regexpi(rows(i).vendor,'nvidia','once')), continue; end
            s=lower(regexprep(rows(i).uuid,'^(?i:GPU-)','')); s=strrep(s,'-','');
            if ~isempty(regexp(s,'^[0-9a-f]{32}$','once')) && any(s~='0')
                targets{end+1}=['GPU-' s(1:8) '-' s(9:12) '-' s(13:16) '-' s(17:20) '-' s(21:32)]; %#ok<AGROW>
            end
        end
    end
    if ~isempty(targets), [managed,~,extra]=nf_resource_os_gpus(blank,unique(targets)); notes=[notes extra]; end
else
    [managed,whole,extra]=nf_resource_os_gpus(blank); notes=[notes extra];
end
disabled={}; if isfield(policy,'disabledDevices'), disabled=policy.disabledDevices; end
[physical,providers,complete,extra]=nf_resource_gpu_inventory(rows,managed,whole,disabled); notes=[notes extra];
end

function limited=allocation_limited()
% Scheduler jobs and explicit visibility masks describe process-local access.
% POSIX differentiates an unset variable from an intentionally empty mask.
keys={'SLURM_JOB_ID','SLURM_JOBID','SLURM_STEP_ID','SLURM_STEPID','SLURM_JOB_GPUS','SLURM_STEP_GPUS', ...
    'PBS_JOBID','LSB_JOBID','JOB_ID','FLUX_URI','COBALT_JOBID','FLUX_JOB_ID', ...
    'CUDA_VISIBLE_DEVICES','ROCR_VISIBLE_DEVICES','HIP_VISIBLE_DEVICES','GPU_DEVICE_ORDINAL', ...
    'NVIDIA_VISIBLE_DEVICES','ZE_AFFINITY_MASK','ONEAPI_DEVICE_SELECTOR','SYCL_DEVICE_FILTER','RUSTICL_ENABLE', ...
    'HSA_VISIBLE_DEVICES','CUDA_DEVICE_ORDINAL','OPENCL_VISIBLE_DEVICES','OCL_VISIBLE_DEVICES', ...
    'GGML_VK_VISIBLE_DEVICES','GPU_VISIBLE_DEVICES','RUSTICL_DEVICE_TYPE'};
values=cellfun(@getenv,keys,'UniformOutput',false); present=~cellfun(@isempty,values);
if ~ispc
    marks=cellfun(@(s) ['"${' s '+x}"'],keys,'UniformOutput',false);
    [rc,out]=system(['/bin/sh -c ''printf "%s\n" ' strjoin(marks,' ') '''']);
    flags=regexp(out,'[^\n]*\n','match');
    if rc~=0 || numel(flags)~=numel(keys), limited=true; return; end
    present=present | strcmp(flags,['x' char(10)]);
end
i=strcmp(keys,'RUSTICL_ENABLE');
% Bare Gallium driver names enable Rusticl on that hardware. An indexed
% list restricts individual devices. RUSTICL_DEVICE_TYPE can make a CPU
% appear to be a GPU. The native gateway enforces the same distinction.
if ~isempty(regexp(getenv('RUSTICL_ENABLE'),'^[a-zA-Z][a-zA-Z0-9_]*(,[a-zA-Z][a-zA-Z0-9_]*)*\z','once')), present(i)=false; end
if strcmp(getenv('NVIDIA_VISIBLE_DEVICES'),'all'), present(strcmp(keys,'NVIDIA_VISIBLE_DEVICES'))=false; end
limited=any(present);
end
