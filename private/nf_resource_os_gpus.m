function [devices,complete,notes]=nf_resource_os_gpus(blank,whitelist)
% Management interfaces describe installed hardware. No row from this
% function authorizes execution. Stable hardware identifiers enable joins.
%
% Descriptive management information augments inventory. Compute capability
% additionally depends on an executable backend and current device visibility.
devices=blank([]); complete=false; notes={};
if nargin<2, whitelist={}; end
if ~isempty(whitelist)
    % Only the UUID-targeted nvidia-smi calls below may run within a job.
elseif ispc
    cmd=['@(Get-CimInstance Win32_VideoController -ErrorAction Stop | ' ...
        'Select-Object Name,PNPDeviceID,DriverVersion,AdapterCompatibility,VideoProcessor) | ConvertTo-Json -Compress'];
    [s,out]=nf_resource_command({'powershell.exe','-NoProfile','-NonInteractive','-Command',cmd},8,1024*1024);
    if s==0, devices=nf_resource_display_info('windows',out); end
elseif ismac
    [s,out]=nf_resource_command({'/usr/sbin/system_profiler','SPDisplaysDataType','-json'},8,1024*1024);
    if s==0, devices=nf_resource_display_info('macos',out); end
else
    [devices,complete]=linux_pci(blank);
end
% Each NVIDIA row is keyed by its board PCI address and runtime UUID. This
% query also works on machines with a display driver but no OpenCL ICD.
% We do not use the board index as a stable identifier.
fields={'pci.bus_id','uuid','driver_version','memory.total','memory.free','compute_cap','name'};
[s,raw]=smi(fields,whitelist);
if s~=0 && s~=127 && s~=124, fields(6)=[]; [s,raw]=smi(fields,whitelist); end
if s==0
    observed=blank([]);
    lines=regexp(strtrim(raw),'\r?\n','split');
    for i=1:numel(lines)
        parts=strtrim(strsplit(lines{i},',','CollapseDelimiters',false)); if numel(parts)<numel(fields), continue, end
        p=lower(parts{1}); if numel(p)==16 && strcmp(p(1:4),'0000'), p=p(5:end); end
        if isempty(regexp(p,'^[0-9a-f]{4}:[0-9a-f]{2}:[0-9a-f]{2}\.[0-7]$','once')), continue, end
        if ~isempty(whitelist) && ~any(strcmpi(parts{2},whitelist)), continue, end
        d=blank; d.pciBusId=p; d.id=['pci-' p]; d.uuid=parts{2}; d.driver=parts{3}; d.vendor='NVIDIA';
        d.totalBytes=str2double(parts{4})*2^20; d.freeBytes=str2double(parts{5})*2^20;
        d.name=strjoin(parts(numel(fields):end),', '); d.platform='NVIDIA management'; d.backend='management';
        if numel(fields)==7
            d.computeCapability=parts{6}; d.architecture=nvidia_arch(parts{6});
        end
        observed(end+1)=d; %#ok<AGROW>
    end
    if ispc && ~isempty(observed)
        nvidiaCim=arrayfun(@(x) strcmp(x.platform,'Windows CIM') && ~isempty(regexpi(x.vendor,'NVIDIA','once')),devices);
        % CIM has no portable GPU PCI address. Carry over descriptive fields
        % only on a globally unique model match, leaving identities separate.
        observed=nf_resource_describe_gpus(observed,devices(nvidiaCim));
        for k=find(nvidiaCim), notes{end+1}=sprintf('Unlinked Windows management observation: %s (%s).',devices(k).name,devices(k).id); end
        devices(nvidiaCim)=[];
    end
    for i=1:numel(observed)
        d=observed(i); j=find(strcmp({devices.pciBusId},d.pciBusId),1);
        if isempty(j), devices(end+1)=d; else, devices(j)=d; end
    end
end
if isempty(devices) && ~complete, notes={'No complete OS-level physical GPU inventory was available.'}; end
end

function [devices,complete]=linux_pci(blank)
% Inventory visible Linux display controllers from PCI sysfs and collect available
% vendor, model, memory and topology properties.
devices=blank([]); root='/sys/bus/pci/devices';
complete=~isempty(regexpi(computer('arch'),'x86_64|glnxa64|amd64','once')) && exist(root,'dir')==7 && exist('/.dockerenv','file')~=2 && exist('/run/.containerenv','file')~=2 && isempty(getenv('container'));
if exist(root,'dir')~=7, return, end
cards=dir(root); names=[]; values={}; kfd=get_kfd();
for i=1:numel(cards)
    key=lower(cards(i).name); if isempty(regexp(key,'^[0-9a-f]{4}:[0-9a-f]{2}:[0-9a-f]{2}\.[0-7]$','once')), continue, end
    folder=fullfile(root,key); c=small_text(fullfile(folder,'class')); v=small_text(fullfile(folder,'vendor'));
    if isempty(c) || isempty(v), complete=false; continue, end
    if ~strncmp(c,'0x03',4) && ~(strncmp(c,'0x1200',6) && any(strcmp(v,{'0x10de','0x1002','0x8086'}))), continue, end
    d=blank; d.pciBusId=key; d.id=['pci-' key]; d.backend='management'; d.platform='Linux PCI sysfs';
    switch lower(v)
        case '0x10de', d.vendor='NVIDIA';
        case '0x1002', d.vendor='AMD';
        case '0x8086', d.vendor='Intel';
        case '0x106b', d.vendor='Apple';
        otherwise, d.vendor=v; complete=false;
    end
    d.name=small_text(fullfile(folder,'product_name'));
    if isempty(d.name)
        if isempty(names)
            [s,data]=nf_resource_command({'lspci','-D','-nn'},4,2*1024*1024);
            if s==0, values=regexp(strtrim(data),'\r?\n','split'); end
            names=1;
        end
        line=values(strncmpi(values,[key ' '],numel(key)+1));
        if ~isempty(line), d.name=regexprep(line{1},'^.*?\]:\s*',''); end
    end
    if isempty(d.name), d.name=[d.vendor ' PCI ' small_text(fullfile(folder,'device'))]; end
    d.totalBytes=str2double(small_text(fullfile(folder,'mem_info_vram_total')));
    used=str2double(small_text(fullfile(folder,'mem_info_vram_used')));
    if isfinite(used) && used>=0 && used<=d.totalBytes, d.freeBytes=d.totalBytes-used; end
    u=small_text(fullfile(folder,'uevent')); drv=regexp(u,'(?:^|\n)DRIVER=([^\n]+)','tokens','once');
    if ~isempty(drv), d.driver=drv{1}; end
    for j=1:numel(kfd)
        if strcmp(key,kfd(j).pci), d.architecture=kfd(j).arch; d.computeUnits=kfd(j).cu; break, end
    end
    if isempty(d.architecture) && strcmp(d.vendor,'AMD'), d.architecture=amd_asic_name(d.name); end
    devices(end+1)=d; %#ok<AGROW>
end
end

function a=amd_asic_name(name)
% Prefer gfx_target_version. On older installations lspci may still identify
% the exact ASIC. Several marketing model numbers span multiple chips.
%
% Resolve recognized AMD chip-name evidence to a reported architecture label when
% explicit generation information is unavailable.
a=''; keys={'TAHITI','PITCAIRN','CAPE VERDE','VERDE','TONGA','POLARIS10','POLARIS11', ...
    'POLARIS12','VEGA10','VEGA20','NAVI10','NAVI12','NAVI14','NAVI21','NAVI22','NAVI23'};
target={'gfx600','gfx601','gfx601','gfx601','gfx802','gfx803','gfx803','gfx803', ...
    'gfx900','gfx906','gfx1010','gfx1011','gfx1012','gfx1030','gfx1031','gfx1032'};
for i=1:numel(keys)
    pattern=regexprep(keys{i},'(\D)(\d+)','$1[ -]?$2');
    if ~isempty(regexpi(name,['(?<![A-Z0-9])' pattern '(?![A-Z0-9])'],'once'))
        a=[keys{i} ' ' target{i}]; return
    end
end
end

function items=get_kfd()
% Read Linux KFD topology records for AMD GPU identification and device properties.
items=struct('pci',{},'arch',{},'cu',{}); root='/sys/class/kfd/kfd/topology/nodes';
if exist(root,'dir')~=7, return, end
nodes=dir(root);
for i=1:numel(nodes)
    if isempty(regexp(nodes(i).name,'^\d+$','once')), continue, end
    folder=fullfile(root,nodes(i).name); gpu=str2double(small_text(fullfile(folder,'gpu_id')));
    if ~isfinite(gpu) || gpu==0, continue, end
    p=small_text(fullfile(folder,'properties')); dom=prop(p,'domain'); loc=prop(p,'location_id');
    if ~isfinite(dom) || ~isfinite(loc), continue, end
    pci=sprintf('%04x:%02x:%02x.%x',dom,floor(loc/256),mod(floor(loc/8),32),mod(loc,8));
    target=prop(p,'gfx_target_version'); arch=''; if isfinite(target) && target>0
        arch=sprintf('gfx%d%d%x',floor(target/10000),mod(floor(target/100),100),mod(target,100));
    end
    cu=prop(p,'simd_count')/prop(p,'simd_per_cu'); if ~isfinite(cu) || fix(cu)~=cu || cu<=0, cu=NaN; end
    items(end+1)=struct('pci',pci,'arch',arch,'cu',cu); %#ok<AGROW>
end
end

function n=prop(text,name)
% Extract one numeric KFD topology property, retaining an unknown result when the
% field is absent.
r=regexp(text,['(?:^|\n)' name '\s+(\d+)'],'tokens','once'); n=NaN;
if ~isempty(r), n=str2double(r{1}); end
end

function a=nvidia_arch(cc)
% Map known NVIDIA compute capabilities to architecture labels and leave unrecognized
% capabilities unclassified.
a=''; if isempty(regexp(cc,'^\d+\.\d+$','once')), return, end
major=sscanf(cc,'%d',1); family='';
switch major
    case 1, family='Tesla'; case 2, family='Fermi'; case 3, family='Kepler'; case 5, family='Maxwell'; case 6, family='Pascal';
    case 7, if strcmp(cc,'7.5'), family='Turing'; else, family='Volta'; end
    case 8, if strcmp(cc,'8.9'), family='Ada'; else, family='Ampere'; end
    case 9, family='Hopper'; case {10,12}, family='Blackwell';
end
a=strtrim([family ' sm_' strrep(cc,'.','')]);
end

function [s,out]=smi(fields,whitelist)
% Query selected NVIDIA management fields through nvidia-smi with the supplied device
% scope and a bounded execution time.
args={'nvidia-smi',['--query-gpu=' strjoin(fields,',')],'--format=csv,noheader,nounits'};
if ~isempty(whitelist), args{end+1}=['--id=' strjoin(whitelist,',')]; end
[s,out]=nf_resource_command(args,5,1024*1024);
end

function text=small_text(path)
% Read optional hardware metadata without letting a missing or inaccessible field
% terminate inventory.
text=''; f=fopen(path,'rb'); if f<0, return, end
cleanup=onCleanup(@() fclose(f)); %#ok<NASGU>
text=strtrim(char(fread(f,65536,'*uint8').'));
end
