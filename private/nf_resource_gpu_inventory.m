function [physical,providers,complete,notes]=nf_resource_gpu_inventory(rows,managed,wholeNode,disabled)
% NF_RESOURCE_GPU_INVENTORY  Join executable endpoints to physical adapters.
% rows comes from the in-process vendor MEX. Each stable provider/device
% identity has its own driver, library, supported precision and timings.
% managed is the OS view. Only UUID or full PCI evidence permits attaching
% memory telemetry or counting multiple providers as the same physical GPU.
% physicalId stays empty for ambiguous provider-to-board relationships.
if nargin<4, disabled={}; end
blank=nf_resource_gpu_record();
physical=managed(:).'; providers=blank([]); notes={}; complete=wholeNode;
if isempty(physical), physical=blank([]); end
for i=1:numel(physical)
    physical(i).registryId=registry_key(physical(i));
    physical(i).physicalId=physical(i).id;
    physical(i).usable=false;
end
if isempty(rows), return; end
if ~isstruct(rows) || ~all(isfield(rows,{'id','backend','library'}))
    complete=false; notes={'Vendor gateway returned an unsupported device record.'}; return
end
for i=1:numel(rows)
    row=rows(i); d=blank;
    for item=fieldnames(d).'
        f=item{1}; if ~isfield(row,f) || isempty(row.(f)), continue; end
        val=row.(f);
        if ischar(d.(f)) && ischar(val), d.(f)=strtrim(val);
        elseif isnumeric(d.(f)) && isnumeric(val) && isscalar(val) && isfinite(val) && val>=0
            d.(f)=double(val);
        elseif islogical(d.(f)) && isscalar(val) && (islogical(val) || (isnumeric(val) && any(val==[0 1])))
            d.(f)=logical(val);
        elseif iscell(d.(f)) && iscellstr(val), d.(f)=val(:).';
        end
    end
    % A complete endpoint identity, including the vendor library, is the
    % minimum needed to associate calibration data with the correct provider.
    if isempty(d.id) || isempty(d.backend) || isempty(d.library) || ...
            sum(strcmp(d.id,{rows.id}))~=1
        complete=false; notes{end+1}='Incomplete or repeated vendor endpoint identity.'; continue
    end
    d.physicalId=''; % Establish this association afresh from the current snapshot.
    d.pciBusId=pci_key(d.pciBusId);
    d.registryId=registry_key(d);
    if ~any(ismember(d.executionOps,{'gemm','cgemm','fft','ifft','chol','trsm','svdvals','permute'})), d.usable=false; end
    direct=matches(d,physical);
    if identity_conflict(d,rows) || identity_conflict(d,managed)
        % Check the entire snapshot, including later rows. Multiple logical
        % devices on one bus cannot borrow whole-board capacity or a physical device ID.
        k=[]; complete=false;
        notes{end+1}=sprintf('Conflicting UUID/PCI identities for %s.',d.id);
    elseif numel(direct)==1
        k=direct(1);
        d.physicalId=physical(k).id;
        % Management can fill missing capacities for this verified board,
        % never the library/driver fingerprint of an executable endpoint.
        fill={'name','architecture','computeCapability','computeUnits','totalBytes','freeBytes', ...
              'processorName','appleGPUCores','managementDriver','memoryDomain','uuid','rocrUuid','pciBusId'};
        d=fill_fields(d,physical(k),fill);
        physical(k)=fill_fields(physical(k),d,{'architecture','computeUnits','computeCapability', ...
            'totalBytes','freeBytes','processorName','appleGPUCores','memoryDomain','uuid','rocrUuid','registryId','pciBusId'});
    elseif isempty(direct) && ~isempty(identity(d)) && all_distinct(d,physical)
        % A runtime can see a board absent from an incomplete OS census.
        % Only add a provisional physical record if the existing boards have
        % comparable identities that establish they are different.
        k=numel(physical)+1; d.physicalId=identity(d);
        b=d; b.id=d.physicalId; b.backend='runtime'; b.library=''; b.executionOps={};
        b.usable=false; physical(k)=b; complete=false;
    else
        k=[]; complete=false;
        notes{end+1}=sprintf('Endpoint %s has no unique physical board match.',d.id);
    end
    d.usable=d.usable && ~nf_compute_device_matches(d,disabled);
    if d.usable && isempty(k) && ~isempty(disabled)
        % Provider IDs can be disabled independently. If a disabled board
        % cannot be distinguished from this endpoint, honor its exclusion.
        for j=1:numel(managed)
            if nf_compute_device_matches(managed(j),disabled) && ...
                    (~all_distinct(d,managed(j)) || identity_conflict(d,managed(j)))
                d.usable=false; break
            end
        end
    end
    d=nvidia_cores(d);
    if ~isempty(k)
        physical(k).usable=physical(k).usable || d.usable;
        if d.fp64Known
            physical(k).fp64=physical(k).fp64 || d.fp64;
            physical(k).fp64Known=true;
        end
        physical(k)=nvidia_cores(physical(k));
    end
    providers(end+1)=d; %#ok<AGROW>
end
% A one-to-one model label can describe a card whose OS lacks its hardware
% ID. It cannot supply current memory, capacity, or relax host reservations.
providers=nf_resource_describe_gpus(providers,managed);
end

function result=fill_fields(result,observed,fields)
% Use a positive observation only to fill previously unknown data.
for i=1:numel(fields)
    f=fields{i}; before=result.(f);
    if isempty(before) || (isnumeric(before) && isnan(before)) || (ischar(before) && strcmp(before,'unknown'))
        result.(f)=observed.(f);
    end
end
end

function idx=matches(d,cards)
% Compare full UUIDs and PCI addresses. Conflicting populated UUID fields
% on the same bus can indicate logical partitions of a physical accelerator.
idx=[]; a=uuid_key(d.uuid); p=pci_key(d.pciBusId);
for k=1:numel(cards)
    c=cards(k); b=uuid_key(c.uuid); q=pci_key(c.pciBusId);
    if ~isempty(p) && ~isempty(q) && ~strcmp(p,q), continue; end
    if ~isempty(a) && ~isempty(b) && ~strcmp(a,b), continue; end
    if ~isempty(d.rocrUuid) && ~isempty(c.rocrUuid) && ~strcmpi(d.rocrUuid,c.rocrUuid), continue; end
    if ~isempty(d.registryId) && ~isempty(c.registryId) && ~strcmp(d.registryId,c.registryId), continue; end
    same=(~isempty(d.registryId) && strcmp(d.registryId,c.registryId)) || ...
        (~isempty(a) && strcmp(a,b)) || (~isempty(p) && strcmp(p,q)) || ...
        (~isempty(d.rocrUuid) && strcmpi(d.rocrUuid,c.rocrUuid)) || ...
        (~isempty(identity(d)) && strcmp(identity(d),c.id));
    if same, idx(end+1)=k; end %#ok<AGROW>
end
end

function result=identity_conflict(d,observations)
% A bus consistent with two distinct runtime UUIDs can be partitioned.
% Conversely the same UUID cannot safely identify two different bus slots.
result=false;
if isempty(observations), return; end
u=uuid_key(d.uuid); vendor=nf_resource_gpu_vendor(d.vendor);
for j=1:numel(observations)
    o=observations(j);
    registry=registry_key(o);
    p=pci_key(nf_resource_value(o,'pciBusId',''));
    if ~isempty(registry) && ~isempty(d.registryId)
        sameRegistry=strcmp(registry,d.registryId);
        if ~isempty(p) && ~isempty(d.pciBusId) && sameRegistry~=strcmp(p,d.pciBusId), result=true; return; end
        v=uuid_key(nf_resource_value(o,'uuid',''));
        if ~isempty(v) && ~isempty(u) && sameRegistry~=strcmp(v,u), result=true; return; end
        maker=nf_resource_gpu_vendor(nf_resource_value(o,'vendor',''));
        if sameRegistry && ~isempty(vendor) && ~isempty(maker) && ~strcmp(vendor,maker), result=true; return; end
    end
    if isempty(p) || isempty(d.pciBusId), continue; end
    if strcmp(p,d.pciBusId) && ~isempty(vendor) && isfield(o,'vendor')
        other=nf_resource_gpu_vendor(o.vendor);
        if ~isempty(other) && ~strcmp(vendor,other), result=true; return; end
    end
    comparable=false; same=false; different=false;
    if ~isempty(u) && isfield(o,'uuid')
        v=uuid_key(o.uuid);
        if ~isempty(v), comparable=true; same=strcmp(u,v); different=~same; end
    end
    if ~isempty(d.rocrUuid) && isfield(o,'rocrUuid') && ~isempty(o.rocrUuid)
        comparable=true; equal=strcmpi(d.rocrUuid,o.rocrUuid);
        same=same || equal; different=different || ~equal;
    end
    if comparable && ((strcmp(p,d.pciBusId) && different) || (~strcmp(p,d.pciBusId) && same))
        result=true; return
    end
end
end

function ok=all_distinct(d,cards)
% Two runtimes can spell the same model or vendor differently. Compare
% like-for-like bus addresses or UUIDs before counting another physical
% board. A repeated bus with conflicting UUIDs can represent partitions.
ok=true; u=uuid_key(d.uuid);
for k=1:numel(cards)
    c=cards(k); v=uuid_key(c.uuid);
    if ~isempty(d.pciBusId) && ~isempty(c.pciBusId)
        if ~strcmpi(d.pciBusId,c.pciBusId), continue; end
    elseif ~isempty(u) && ~isempty(v) && ~strcmp(u,v)
        continue
    elseif ~isempty(d.registryId) && ~isempty(c.registryId) && ~strcmp(d.registryId,c.registryId)
        continue
    end
    ok=false; return
end
end

function key=identity(d)
% Use a hardware-derived provisional ID only when the OS has no board census.
key=''; id=uuid_key(d.uuid);
if ~isempty(id), key=['uuid-' id];
elseif ~isempty(d.rocrUuid), key=['rocr-' lower(d.rocrUuid)];
elseif ~isempty(d.pciBusId), key=['pci-' d.pciBusId];
elseif ~isempty(d.registryId), key=['registry-' d.registryId];
end
end

function key=registry_key(d)
% IOKit registryID is a 64-bit integer. Preserve it as hexadecimal text so
% values above flintmax remain distinct across Metal and Apple OpenCL APIs.
key=lower(nf_resource_value(d,'registryId',''));
if isempty(key) && strcmp(nf_resource_value(d,'idSource',''),'registry-id')
    token=regexp(lower(d.id),'^(?:mps|clfft|clblast)-registry-([0-9a-f]{1,16})$','tokens','once');
    if ~isempty(token), key=token{1}; end
end
if isempty(regexp(key,'^[0-9a-f]{1,16}$','once')), key=''; return; end
key=regexprep(key,'^0+','');
end

function key=uuid_key(x)
% Normalize a full GPU UUID to hexadecimal digits for comparison. Return an empty key
% for a partial or malformed identifier.
key=lower(regexprep(x,'^(?i:GPU-)',''));
if isempty(regexp(key,'^(?:[a-f0-9]{32}|[a-f0-9]{8}(?:-[a-f0-9]{4}){3}-[a-f0-9]{12})$','once'))
    key=''; return
end
key=strrep(key,'-','');
if all(key=='0'), key=''; end
end

function key=pci_key(x)
% Normalize a PCI domain, bus, device and function address for matching observations
% of the same controller.
v=regexp(lower(x),'^(?:0000)?([0-9a-f]{4}:[0-9a-f]{2}:[0-9a-f]{2}\.[0-7])$','tokens','once');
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
