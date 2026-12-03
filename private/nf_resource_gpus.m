function [devices,measurements,notes,complete,worker,restricted] = nf_resource_gpus(action,policy,progress)
% Inventory and calibrate only devices visible within the current allocation.
% Driver discovery is independent of MATLAB Parallel Computing Toolbox.
%
% Return worker and management observations, benchmark measurements, discovery notes
% and allocation-completeness flags for callers deciding whether devices are routable.
if ~ischar(action) || ~any(strcmp(action,{'probe','bench'}))
    error('NeuroFreq:ResourceGPUAction','Expected probe or bench.');
end
if nargin < 2, policy=struct(); end
if nargin < 3, progress=@() []; end
blank = nf_resource_gpu_record(); devices = blank([]); measurements = struct([]); notes = {}; complete=false; worker='';
[restricted,allowed,numericCount,allowedAMD] = restriction();
if restricted && isempty(allowed) && isempty(allowedAMD) && numericCount==0
    notes={'GPU visibility is restricted. The allocation could not be independently matched to GPU hardware identifiers. GPU enumeration and calibration were skipped.'}; return
end
[worker,workerNote] = find_worker(policy,action);
if ~isempty(workerNote), notes{end+1}=workerNote; end
if ~isempty(worker)
    [report,msg]=run_worker(worker,{'probe'},12);
    if ~isempty(msg), notes{end+1}=msg; end
    if ~isempty(report) && strcmp(report.status,'ok')
        for i=1:numel(report.devices)
            d=normalize(report.devices(i),blank);
            key=uuid_key(d.uuid);
            nvidia=~isempty(regexpi(d.vendor,'NVIDIA','once'));
            amd=~isempty(regexpi(d.vendor,'AMD|Advanced Micro Devices','once'));
            if ~isempty(d.id) && (~restricted || (nvidia && (any(strcmp(key,allowed)) || ...
                    (numericCount>0 && ~isempty(key)))) || (amd && any(strcmpi(d.rocrUuid,allowedAMD))))
                devices=merge_device(devices,d);
            end
        end
    end
end
if restricted
    if numericCount>0 && numel(devices)~=numericCount, devices=blank([]); end
    if ~isempty(allowed) && numel(devices)~=numel(allowed), devices=blank([]); end
    if ~isempty(allowedAMD) && (~all(ismember(lower_cell(allowedAMD),lower_cell({devices.rocrUuid}))) || numel(devices)~=numel(allowedAMD)), devices=blank([]); end
    if ~isempty(devices) && isempty(allowedAMD)
        targets=cellfun(@canonical_nvidia_uuid,{devices.uuid},'UniformOutput',false);
        if all(~cellfun(@isempty,targets))
            [managed,~,~]=nf_resource_os_gpus(blank,targets);
            for j=1:numel(managed), devices=merge_device(devices,managed(j)); end
        end
    end
    notes{end+1}='GPU inventory is limited to independently UUID-matched devices in this job. Machine-wide management probes were skipped.';
else
    [managed,osComplete,osNotes]=nf_resource_os_gpus(blank);
    notes=[notes osNotes];
    devices=nf_resource_describe_gpus(devices,managed);
    % An ICD without either stable identifier cannot be joined to OS records.
    % Keep usable records and disclose any unresolvable cross-source ambiguity.
    ambiguous=false;
    for i=1:numel(managed)
        [devices,unresolved]=merge_device(devices,managed(i));
        ambiguous=ambiguous || unresolved;
        if unresolved, notes{end+1}=sprintf('Unlinked management observation: %s, id %s, PCI %s, UUID %s.',managed(i).name,managed(i).id,managed(i).pciBusId,managed(i).uuid); end
    end
    if ambiguous, notes{end+1}='Some management records lacked a verifiable hardware link. Unique model matches can supply descriptive fields only.'; end
    % An OpenCL adapter outside the set of physical PCI devices reported by
    % the OS makes a whole-machine claim ambiguous (e.g. virtual adapters).
    physical={managed.pciBusId};
    matched=all(arrayfun(@(d) ~d.usable || (~isempty(d.pciBusId) && any(strcmp(d.pciBusId,physical))),devices));
    complete=osComplete && ~ambiguous && matched;
end
blocked={}; if isfield(policy,'disabledDevices'), blocked=policy.disabledDevices; end
for i=1:numel(devices)
    devices(i)=nvidia_cores(devices(i));
    if any(strcmp(devices(i).id,blocked)) || (~isempty(devices(i).uuid) && any(strcmpi(devices(i).uuid,blocked))) || ...
            (~isempty(devices(i).rocrUuid) && any(strcmpi(devices(i).rocrUuid,blocked)))
        devices(i).usable=false;
    end
end
if strcmp(action,'bench') && ~isempty(worker)
    for i=1:numel(devices)
        if ~devices(i).usable, continue, end
        progress();
        [report,msg]=run_worker(worker,{'bench','--device',devices(i).id},45);
        if ~isempty(msg), notes{end+1}=msg; end
        if isempty(report) || ~any(strcmp(report.status,{'ok','partial'})), continue, end
        rows=report.measurements;
        if ~isstruct(rows) || ~all(isfield(rows,{'id','operation','precision','n','seconds','correct'})), continue, end
        rows=rows(strcmp({rows.id},devices(i).id));
        for k=1:numel(rows)
            if isempty(rows(k).seconds) || ~isnumeric(rows(k).seconds) || ~isscalar(rows(k).seconds), rows(k).seconds=NaN; end
        end
        if ~isempty(rows), measurements=[measurements(:);rows(:)]; end %#ok<AGROW>
    end
end
end

function d=normalize(row,d)
% Map worker observations to the shared device schema, keeping advertised FP64
% capability distinct from missing precision evidence.
fields=fieldnames(d);
for j=1:numel(fields)
    key=fields{j}; if ~isfield(row,key), continue, end
    x=row.(key); if isempty(x), continue, end
    if iscell(d.(key)) && iscellstr(x), d.(key)=x(:).';
    elseif ischar(d.(key)) && ischar(x), d.(key)=strtrim(x);
    elseif isnumeric(d.(key)) && isnumeric(x) && isscalar(x) && isfinite(x) && x>=0, d.(key)=double(x);
    elseif islogical(d.(key)) && (islogical(x) || isnumeric(x)) && isscalar(x) && isfinite(x), d.(key)=logical(x);
    end
end
d.pciBusId=pci_key(d.pciBusId);
d.fp64Known=isfield(row,'fp64') && isscalar(row.fp64) && (islogical(row.fp64) || isnumeric(row.fp64)) && isfinite(row.fp64);
d.usable=~isempty(d.id) && (~isfield(row,'usable') || (isscalar(row.usable) && isequal(logical(row.usable),true)));
end

function [out,ambiguous]=merge_device(out,d)
% Correlate worker and management records by stable identity, surfacing ambiguous
% matches so a caller cannot silently merge distinct devices.
ambiguous=false; if isempty(out), out=d; return, end
idx=[]; key=uuid_key(d.uuid); p=pci_key(d.pciBusId);
for k=1:numel(out)
    % A physical GPU can expose both Metal and OpenCL. Their binaries,
    % memory budgets and benchmark results belong to distinct providers.
    if d.usable && out(k).usable && ~strcmp(d.backend,out(k).backend), continue; end
    eqUUID=~isempty(key) && strcmp(key,uuid_key(out(k).uuid));
    eqPCI=~isempty(p) && strcmp(p,pci_key(out(k).pciBusId));
    % Distinct logical devices, including partitions with distinct UUIDs,
    % can share a PCI address. An exact UUID outranks a PCI match.
    if eqUUID, idx=k; break, end
    if eqPCI && (isempty(key) || isempty(uuid_key(out(k).uuid))), idx(end+1)=k; end %#ok<AGROW>
    if ~isempty(d.id) && strcmp(d.id,out(k).id), idx=k; break, end
end
if numel(idx)==1
    fields=fieldnames(d);
    for j=1:numel(fields)
        f=fields{j}; prev=out(idx).(f); val=d.(f);
        if isempty(prev) || (ischar(prev) && strcmp(prev,'unknown')) || (isnumeric(prev) && isnan(prev))
            out(idx).(f)=val;
        end
    end
    if ~out(idx).fp64Known && d.fp64Known, out(idx).fp64Known=true; out(idx).fp64=d.fp64; end
elseif ~isempty(idx)
    ambiguous=true;
elseif ~d.usable && any(arrayfun(@(x) x.usable && ...
        (isempty(uuid_key(x.uuid)) || isempty(key)) && (isempty(x.pciBusId) || isempty(p)),out))
    ambiguous=true;
else
    out(end+1)=d;
end
end

function key=uuid_key(x)
% Normalize a full GPU UUID to hexadecimal digits for comparison. Return an empty key
% for a partial or malformed identifier.
key=lower(regexprep(x,'^(?i:GPU-)','')); key=strrep(key,'-','');
if isempty(regexp(key,'^[0-9a-f]{32}$','once')), key=''; end
end

function x=canonical_nvidia_uuid(x)
% Format a validated 128-bit device identity in NVIDIA's grouped GPU-UUID spelling for
% allowlist matching.
s=uuid_key(x); x=''; if isempty(s), return, end
x=['GPU-' s(1:8) '-' s(9:12) '-' s(13:16) '-' s(17:20) '-' s(21:32)];
end

function key=pci_key(x)
% Normalize a PCI domain, bus, device and function address for matching observations
% of the same controller.
v=regexp(lower(x),'^(?:[0-9a-f]{4})?([0-9a-f]{4}:[0-9a-f]{2}:[0-9a-f]{2}\.[0-7])$','tokens','once');
if isempty(v), key=''; else, key=v{1}; end
end

function d=nvidia_cores(d)
% NVIDIA Pascal Tuning Guide, section 1.4.1.1, documents physical lanes per SM.
% https://docs.nvidia.com/cuda/archive/12.3.1/pascal-tuning-guide/index.html
%
% Derive generation-specific core counts only for known Pascal variants and a valid
% observed active multiprocessor count.
if isempty(regexpi(d.vendor,'NVIDIA','once')), return, end
sm=d.computeUnits; if ~isfinite(sm) || sm<=0 || sm~=fix(sm), return, end
if ~isempty(regexpi(d.name,'^(?:NVIDIA )?(?:Tesla )?P4$','once')) && ...
        (strcmp(d.computeCapability,'6.1') || ~isempty(strfind(d.architecture,'sm_61'))) && sm<=20
    fp32=128; fp64=4; chip='GP104';
elseif ~isempty(regexpi(d.name,'^(?:NVIDIA )?(?:Tesla )?P100(?:[- ](?:SXM2|PCIE))?(?:[- ](?:12|16)GB)?$','once')) && ...
        (strcmp(d.computeCapability,'6.0') || ~isempty(strfind(d.architecture,'sm_60'))) && sm<=60
    fp32=64; fp64=32; chip='GP100';
else, return
end
if isnan(d.coresFP32), d.coresFP32=sm*fp32; end
if isnan(d.coresFP64), d.coresFP64=sm*fp64; end
if isnan(d.coresTensor), d.coresTensor=0; end
d.coreCountSource=['Reported active SMs × lanes per SM, NVIDIA Pascal Tuning Guide (' chip ').'];
end

function [restricted,allowed,numericCount,allowedAMD]=restriction()
% Interpret scheduler context and device-visibility variables, preserving the
% distinction between identifiable devices and a count of local ordinals.
numericCount=0; allowedAMD={};
job={'SLURM_JOB_ID','SLURM_JOBID','SLURM_STEP_ID','SLURM_JOB_GPUS','SLURM_STEP_GPUS','PBS_JOBID','LSB_JOBID','JOB_ID','FLUX_URI','COBALT_JOBID','FLUX_JOB_ID'};
mask={'CUDA_VISIBLE_DEVICES','ROCR_VISIBLE_DEVICES','HIP_VISIBLE_DEVICES','GPU_DEVICE_ORDINAL', ...
    'NVIDIA_VISIBLE_DEVICES','ZE_AFFINITY_MASK','ONEAPI_DEVICE_SELECTOR','SYCL_DEVICE_FILTER','RUSTICL_ENABLE', ...
    'HSA_VISIBLE_DEVICES','CUDA_DEVICE_ORDINAL','OPENCL_VISIBLE_DEVICES'};
keys=[job mask]; present=~cellfun(@isempty,cellfun(@getenv,keys,'UniformOutput',false));
% POSIX preserves empty environment variables, including an empty CUDA mask.
if ~ispc
    expr=cellfun(@(s) ['"${' s '+x}"'],keys,'UniformOutput',false);
    [st,out]=system(['/bin/sh -c ''printf "%s\\n" ' strjoin(expr,' ') '''']);
    if st~=0, restricted=true; allowed={}; return, end
    flags=regexp(out,'[^\n]*\n','match');
    if numel(flags)~=numel(keys), restricted=true; allowed={}; return, end
    present=present | strcmp(flags,['x' char(10)]);
end
restricted=any(present); allowed={};
% An ICD/driver enable flag alone does not place the host inside a job.
% An explicit per-device Rusticl mask does restrict management discovery.
rust=find(strcmp(keys,'RUSTICL_ENABLE')); nvidia=find(strcmp(keys,'NVIDIA_VISIBLE_DEVICES'));
if present(rust) && isempty(strfind(getenv('RUSTICL_ENABLE'),':')), present(rust)=false; end
if ~any(present(1:numel(job))) && strcmp(getenv('NVIDIA_VISIBLE_DEVICES'),'all'), present(nvidia)=false; end
restricted=any(present);
if ~restricted || ~any(present(1:2)), return, end
rocr=find(strcmp(keys,'ROCR_VISIBLE_DEVICES'));
if present(rocr)
    if any(present(setdiff([6:numel(job) numel(job)+1:numel(keys)],rocr))), return, end
    ids=strsplit(getenv('ROCR_VISIBLE_DEVICES'),',');
    if all(~cellfun(@isempty,regexp(ids,'^(?i:GPU-)[0-9a-fA-F]{16}$','once'))) && numel(unique(lower_cell(ids)))==numel(ids)
        allowedAMD=ids;
    end
    return
end
other=setdiff([6:numel(job) numel(job)+2:numel(keys)],nvidia);
if any(present(other)), return, end
parts=strsplit(getenv('CUDA_VISIBLE_DEVICES'),',');
pat='^(?i:GPU-)[0-9A-Fa-f]{8}-[0-9A-Fa-f]{4}-[0-9A-Fa-f]{4}-[0-9A-Fa-f]{4}-[0-9A-Fa-f]{12}$';
if isempty(parts) || numel(unique(parts))~=numel(parts), return, end
if present(nvidia) && ~strcmp(getenv('NVIDIA_VISIBLE_DEVICES'),'all')
    nv=strsplit(getenv('NVIDIA_VISIBLE_DEVICES'),',');
    if ~all(~cellfun(@isempty,regexp(nv,pat,'once'))), return, end
else, nv={}; end
if all(~cellfun(@isempty,regexp(parts,pat,'once')))
    if ~isempty(nv) && ~all(ismember(lower_cell(parts),lower_cell(nv))), return, end
    allowed=cellfun(@uuid_key,parts,'UniformOutput',false);
elseif all(~cellfun(@isempty,regexp(parts,'^(0|[1-9][0-9]*)$','once')))
    % Only the native worker can establish CUDA local ordinal -> full UUID ->
    % OpenCL hardware identity. Management tools cannot substitute for it.
    numericCount=numel(parts);
end
end

function out=lower_cell(values)
% Normalize a cell array of text identifiers to lowercase before checking allocation
% membership.
out=cellfun(@lower,values,'UniformOutput',false);
end

function [r,msg]=run_worker(worker,args,seconds)
% Run a bounded worker invocation and decode its structured output, returning a
% diagnostic when execution or decoding fails.
r=[]; msg=''; [s,out]=nf_resource_command([{worker} args],seconds,2*1024*1024);
if s~=0, msg=sprintf('GPU worker %s failed (exit %d).',args{1},s); return, end
try
    x=jsondecode(out);
    if ~isscalar(x) || ~isstruct(x) || ~all(isfield(x,{'schemaVersion','devices','measurements','status'})) || ...
            ~isequal(x.schemaVersion,1) || ~ischar(x.status) || (~isempty(x.devices) && ~isstruct(x.devices)), error('Invalid report'); end
    r=x;
    if ~strcmp(r.status,'ok') && isfield(r,'message') && ischar(r.message), msg=r.message; end
catch
    msg='GPU worker returned an unsupported or incomplete inventory document.';
end
end

function [path,msg]=find_worker(policy,action)
% Find the configured resource worker or build a candidate when permitted by policy
% and action. Return a diagnostic if none is usable.
path=''; msg=''; root=fileparts(fileparts(mfilename('fullpath')));
explicit=''; if isfield(policy,'worker'), explicit=policy.worker; end
if isempty(explicit), explicit=getenv('NF_RESOURCE_GPU_WORKER'); end
if ~isempty(explicit)
    if isempty(regexp(explicit,'^(?:/|[A-Za-z]:[/\\]|\\\\)','once')) || exist(explicit,'file')~=2
        msg='Configured GPU worker must be an existing absolute executable path.'; return
    end
    path=explicit; return
end
exe='nf_resource_gpu'; if ispc, exe=[exe '.exe']; end
native=fullfile(root,'native'); platform=computer('arch');
candidate={fullfile(native,platform,exe),fullfile(native,exe)};
for i=1:numel(candidate), if exist(candidate{i},'file')==2, path=candidate{i}; return, end, end
source=fullfile(native,'nf_resource_gpu.cpp');
if ~isfield(policy,'cacheDir') || isempty(policy.cacheDir) || exist(source,'file')~=2
    msg='Native GPU worker is unavailable. Only management inventory is available.'; return
end
% Cache key follows the worker source. Updating the bundle never picks up a
% worker built from a different revision on the same host.
[~,sourceKey]=nf_resource_worker_key('');
if isempty(sourceKey), msg='Worker inputs could not be fingerprinted.'; return; end
% A full SHA-256 for each component exceeds common filename limits. Keep a
% compact cache directory; the full binary/source identity gates dispatch.
if exist('OCTAVE_VERSION','builtin'), key=hash('sha256',sourceKey);
else
    key=regexprep(sourceKey,'([a-f0-9]{16})[a-f0-9]{48}','$1');
end
folder=fullfile(policy.cacheDir,'native',['gpu-v1-' platform '-' key]);
installed=fullfile(folder,exe); if exist(installed,'file')==2, path=installed; return, end
if strcmp(action,'probe'), msg='GPU worker is not built yet. Calibration attempts a local build.'; return, end
[ok,~]=mkdir(folder); if ~ok, msg='GPU worker cache is not writable.'; return, end
staging=tempname(folder); [ok,~]=mkdir(staging); if ~ok, msg='GPU worker staging directory unavailable.'; return, end
clean=onCleanup(@() rmdir(staging,'s')); %#ok<NASGU>
binary=fullfile(staging,exe);
if ispc
    project=fullfile(native,'CMakeLists.txt'); st=127;
    if exist(project,'file')==2
        [st,~]=nf_resource_command({'cmake','-S',native,'-B',staging},30,1024*1024);
        if st==0, [st,~]=nf_resource_command({'cmake','--build',staging,'--config','Release'},90,1024*1024); end
        if exist(binary,'file')~=2, binary=fullfile(staging,'Release',exe); end
    end
else
    argv={'c++','-std=c++11','-O2',source,'-o',binary};
    if ismac
        metal=fullfile(native,'nf_compute_metal.mm');
        [st,~]=nf_resource_command([argv {'-DNF_HAVE_METAL=1','-fobjc-arc',metal, ...
            '-framework','Foundation','-framework','Metal'}],60,1024*1024,16*2^20);
        if st~=0, [st,~]=nf_resource_command(argv,60,1024*1024,16*2^20); end
    else
        [st,~]=nf_resource_command([argv {'-ldl'}],60,1024*1024,16*2^20);
    end
end
if st~=0 || exist(binary,'file')~=2, msg='Optional GPU worker build unavailable or failed. A compiler or a prebuilt worker can enable OpenCL detection.'; return, end
if exist(installed,'file')~=2, [ok,~]=movefile(binary,installed); else, ok=true; end
if ok || exist(installed,'file')==2, path=installed; else, msg='GPU worker build could not be published to the cache.'; end
end
