function [cpu, memory, host] = nf_resource_host(procRoot,session)
% Discover OS-visible hardware and separately estimate this process's budget.
% NaN or an empty string/list means unknown. Headroom is a changing ceiling,
% shared with other work in the same OS, cgroup, or scheduler allocation.
% An optional procfs mount allows Linux parsers to inspect captured fixtures.
% session optionally supplies CPU topology from the current machine's active
% NF session. Affinity, available memory and scheduler limits are read anew.
%
% CPU topology describes observed hardware. Affinity, scheduler and memory limits can
% reduce what the current process can actually use.
if nargin<1 || isempty(procRoot), procRoot = '/proc'; end
if nargin<2, session=[]; end
cpu = struct('model','','sockets',NaN,'coresPerSocket',NaN, ...
    'coreCountsBySocket',[],'threadsPerCore',NaN,'physicalCores',NaN, ...
    'logicalThreads',NaN,'availableThreads',NaN,'affinityThreads',NaN, ...
    'affinityList','','quotaCPUs',NaN,'schedulerThreads',NaN, ...
    'clockMHz',NaN,'maxClockMHz',NaN,'isa',{{}});
memory = struct('totalBytes',NaN,'availableBytes',NaN,'hostAvailableBytes',NaN, ...
    'cgroupLimitBytes',NaN,'cgroupHeadroomBytes',NaN,'schedulerLimitBytes',NaN, ...
    'addressSpaceHeadroomBytes',NaN,'availabilitySource','');
host = struct('name','','os','','arch','','inAllocation',false, ...
    'inventoryComplete',false,'scope','','restrictionReasons',{{}});
reasons = {};
if ispc
    host.os = 'Windows';
    host.name = getenv('COMPUTERNAME');
    host.arch = getenv('PROCESSOR_ARCHITEW6432');
    if isempty(host.arch), host.arch = getenv('PROCESSOR_ARCHITECTURE'); end
    [cpu,memory,reasons] = windows_hardware(cpu,memory);
elseif ismac
    host.os = 'macOS';
    host.name = run({'uname','-n'}); host.arch = run({'uname','-m'});
    [cpu,memory,reasons] = mac_hardware(cpu,memory);
elseif isunix
    % A process cannot migrate between machines during an NF call. On the
    % dispatch path, reuse only static topology from the current initialized
    % session. The process's current affinity, limits and memory may change.
    static={'model','sockets','coresPerSocket','coreCountsBySocket','threadsPerCore', ...
        'physicalCores','logicalThreads','clockMHz','maxClockMHz','isa'};
    reuse=isstruct(session) && isfield(session,'host') && isfield(session,'cpu') && ...
        strcmp(nf_resource_value(session.host,'os',''),'Linux') && ...
        isfield(session.host,'arch') && all(isfield(session.cpu,static));
    if reuse, host.os='Linux'; else, host.os=run({'uname','-s'}); end
    host.name = strtrim(readtext(fullfile(procRoot,'sys/kernel/hostname')));
    if isempty(host.name), host.name = run({'uname','-n'}); end
    if reuse, host.arch=session.host.arch; else, host.arch=run({'uname','-m'}); end
    if strcmp(host.os,'Linux') || exist(fullfile(procRoot,'cpuinfo'),'file')
        host.os = 'Linux';
        if reuse
            for i=1:numel(static), cpu.(static{i})=session.cpu.(static{i}); end
        else
            cpu=linux_topology(cpu,procRoot);
        end
        [cpu,memory,reasons] = linux_budget(cpu,memory,procRoot);
    end
end
if isempty(host.arch), host.arch = computer; end

host.inAllocation = ~isempty(getenv('SLURM_JOB_ID')) || ...
    ~isempty(getenv('SLURM_JOBID')) || ~isempty(getenv('SLURM_STEP_ID'));
if host.inAllocation
    reasons{end+1} = 'Slurm allocation';
    perTask = positive(getenv('SLURM_CPUS_PER_TASK'));
    perNode = positive(getenv('SLURM_CPUS_ON_NODE'));
    if isnan(perNode)
        perNode = allocation_node_cpus(getenv('SLURM_JOB_CPUS_PER_NODE'),getenv('SLURM_NODEID'));
    end
    if isnan(perTask) && ~isempty(getenv('SLURM_PROCID')) && positive(getenv('SLURM_NTASKS')) > 1
        % srun assigns one CPU per task by default.
        perTask = 1;
    end
    cpu.schedulerThreads = min_known([perTask perNode]);
    perNodeMiB = positive(getenv('SLURM_MEM_PER_NODE'));
    perCPUMiB = positive(getenv('SLURM_MEM_PER_CPU'));
    perGPUMiB = positive(getenv('SLURM_MEM_PER_GPU'));
    nodeGPUs = positive(getenv('SLURM_GPUS_ON_NODE'));
    memory.schedulerLimitBytes = min_known([perNodeMiB perCPUMiB*perNode perGPUMiB*nodeGPUs])*2^20;
end
if isfinite(memory.addressSpaceHeadroomBytes)
    reasons{end+1} = 'process address space limit';
end
if cpu.affinityThreads < cpu.logicalThreads
    reasons{end+1} = 'restricted CPU affinity';
end
quotaThreads = max(1,floor(cpu.quotaCPUs));
if isnan(cpu.quotaCPUs), quotaThreads = NaN; end
cpu.availableThreads = min_known([cpu.logicalThreads cpu.affinityThreads ...
    quotaThreads cpu.schedulerThreads]);
memory.availableBytes = min_known([memory.hostAvailableBytes memory.cgroupHeadroomBytes ...
    memory.cgroupLimitBytes memory.schedulerLimitBytes memory.addressSpaceHeadroomBytes]);
topology = [cpu.sockets cpu.coresPerSocket cpu.threadsPerCore ...
    cpu.physicalCores cpu.logicalThreads memory.totalBytes];
if any(~isfinite(topology)) || isempty(host.name)
    reasons{end+1} = 'incomplete or nonuniform node topology';
end
host.inventoryComplete = isempty(reasons);
host.restrictionReasons = reasons;
if host.inventoryComplete
    host.scope = 'OS-visible node';
else
    host.scope = strjoin(reasons,', ');
end
end

function cpu=linux_topology(cpu,procRoot)
% Count distinct physical sockets, cores and logical CPUs from Linux cpuinfo,
% with lscpu as a topology fallback. ISA intersection describes all cores.
info = readtext(fullfile(procRoot,'cpuinfo'));
records = regexp(strtrim(info),'\r?\n\s*\n','split');
online = []; sockets = []; cores = []; commonFlags = {}; nFlags = 0;
for i = 1:numel(records)
    r = records{i};
    id = field_number(r,'processor');
    if ~isfinite(id), continue; end
    online(end+1) = id; %#ok<AGROW>
    sockets(end+1) = field_number(r,'physical id'); %#ok<AGROW>
    cores(end+1) = field_number(r,'core id'); %#ok<AGROW>
    flags = line_field(r,'flags');
    if isempty(flags), flags = line_field(r,'Features'); end
    if ~isempty(flags)
        token = regexp(lower(flags),'\S+','match');
        if nFlags == 0, commonFlags = token; else, commonFlags = intersect(commonFlags,token,'stable'); end
        nFlags = nFlags+1;
    end
end
if nFlags > 0 && nFlags == numel(online), cpu.isa = commonFlags; end
cpu.model = line_field(info,'model name');
if isempty(cpu.model), cpu.model = line_field(info,'Hardware'); end
if isempty(cpu.model), cpu.model = line_field(info,'Processor'); end
cpu.clockMHz = field_number(info,'cpu MHz');
freq = positive(readtext('/sys/devices/system/cpu/cpu0/cpufreq/cpuinfo_max_freq'));
cpu.maxClockMHz = freq/1000;
if ~isempty(online), cpu.logicalThreads = numel(online); end
if isempty(online) || any(~isfinite([sockets cores]))
    csv = run({'lscpu','-p=CPU,SOCKET,CORE'});
    values = regexp(csv,'(?m)^\s*(\d+),(\d+),(\d+)\s*$','tokens');
    if ~isempty(values)
        t = cell2mat(cellfun(@(v) str2double(v(:)).',values(:),'UniformOutput',false));
        online = t(:,1).'; sockets = t(:,2).'; cores = t(:,3).';
        cpu.logicalThreads = numel(online);
    end
end
if ~isempty(online) && all(isfinite([sockets cores]))
    pkgs = unique(sockets);
    cpu.sockets = numel(pkgs);
    cpu.coreCountsBySocket = arrayfun(@(s) numel(unique(cores(sockets==s))),pkgs);
    cpu.coresPerSocket = uniform(cpu.coreCountsBySocket);
    cpu.physicalCores = sum(cpu.coreCountsBySocket);
    [~,~,coreIndex] = unique([sockets(:) cores(:)],'rows');
    cpu.threadsPerCore = uniform(accumarray(coreIndex,1));
end
end

function [cpu,mem,reasons]=linux_budget(cpu,mem,procRoot)
% Read affinity, CPU quota, process address limits and live RAM from procfs
% and applicable cgroups. Recompute these for both inventory and dispatch.
status = readtext(fullfile(procRoot,'self/status'));
[~,cpu.affinityList] = cpu_list(line_field(status,'Cpus_allowed_list'));
cpu.affinityThreads = cpu_list(cpu.affinityList);
meminfo = readtext(fullfile(procRoot,'meminfo'));
mem.totalBytes = kib(meminfo,'MemTotal');
mem.hostAvailableBytes = kib(meminfo,'MemAvailable');
mem.availabilitySource = '/proc/meminfo MemAvailable';
if isnan(mem.hostAvailableBytes)
    mem.hostAvailableBytes = kib(meminfo,'MemFree');
    mem.availabilitySource = '/proc/meminfo MemFree (conservative)';
end
limits = readtext(fullfile(procRoot,'self/limits'));
tok = regexp(limits,'(?m)^Max address space\s+(\d+)\s','tokens','once');
if ~isempty(tok)
    sizeBytes = kib(status,'VmSize');
    if isfinite(sizeBytes), mem.addressSpaceHeadroomBytes = max(0,str2double(tok{1})-sizeBytes); end
end
mounts = readtext(fullfile(procRoot,'self/mountinfo')); cg = readtext(fullfile(procRoot,'self/cgroup'));
[cpu,mem] = cgroup_hardware(cpu,mem,mounts,cg);
reasons = {};
if isfinite(cpu.quotaCPUs) || isfinite(mem.cgroupLimitBytes)
    reasons{end+1} = 'cgroup limits';
end
if exist('/.dockerenv','file') || exist('/run/.containerenv','file') || ...
        ~isempty(getenv('container')) || ...
        ~isempty(regexpi([mounts cg],'docker|containerd|kubepods|libpod|kata-containers|lxc[/-]','once'))
    reasons{end+1} = 'container';
elseif any(strcmp(cpu.isa,'hypervisor')) || ...
        ~isempty(regexpi(readtext('/sys/class/dmi/id/product_name'),'virtual|kvm|vmware|virtualbox','once'))
    reasons{end+1} = 'virtual machine';
end
end

function [cpu,mem] = cgroup_hardware(cpu,mem,mounts,cg)
% Resolve controller mounts against process membership, including a namespace
% rooted at a subgroup. Parent limits can be tighter than the leaf's limits.
%
% Use applicable CPU and memory limits from the process's cgroup hierarchy to bound
% its effective resources.
groups = regexp(cg,'(?m)^\d+:([^:\n]*):([^\n]*)$','tokens');
lines = regexp(mounts,'\n','split');
for i = 1:numel(lines)
    parts = regexp(lines{i},' - ','split');
    if numel(parts)~=2, continue; end
    left = regexp(parts{1},'\S+','match'); right = regexp(parts{2},'\S+','match');
    if numel(left)<5 || numel(right)<3 || ~any(strcmp(right{1},{'cgroup','cgroup2'})), continue; end
    root = mount_path(left{4}); point = mount_path(left{5});
    v2 = strcmp(right{1},'cgroup2');
    controllers = strsplit(right{3},',');
    for j = 1:numel(groups)
        group = groups{j};
        if v2
            if ~isempty(group{1}), continue; end
            useCPU = true; useMem = true; useSet = true;
        else
            active = intersect(strsplit(group{1},','),controllers);
            useCPU = any(strcmp(active,'cpu')); useMem = any(strcmp(active,'memory'));
            useSet = any(strcmp(active,'cpuset'));
            if ~(useCPU || useMem || useSet), continue; end
        end
        rel = group{2};
        if strcmp(rel,root), rel = '';
        elseif numel(root)>1 && strncmp(rel,[root '/'],numel(root)+1), rel = rel(numel(root)+1:end); end
        if ~isempty(regexp(rel,'(^|/)\.\.(/|$)','once')), continue; end
        level = fullfile(point,regexprep(rel,'^/+',''));
        level = regexprep(level,'/+$','');
        while ~isempty(level) && (strcmp(level,point) || strncmp(level,[point '/'],numel(point)+1))
            if useCPU
                if v2
                    vals = regexp(strtrim(readtext(fullfile(level,'cpu.max'))),'\s+','split');
                    quota = NaN;
                    if numel(vals)==2, quota = positive(vals{1})/positive(vals{2}); end
                else
                    quota = positive(readtext(fullfile(level,'cpu.cfs_quota_us'))) / ...
                        positive(readtext(fullfile(level,'cpu.cfs_period_us')));
                end
                cpu.quotaCPUs = min_known([cpu.quotaCPUs quota]);
            end
            if useMem
                if v2, limitFile = 'memory.max'; usageFile = 'memory.current';
                else, limitFile = 'memory.limit_in_bytes'; usageFile = 'memory.usage_in_bytes'; end
                bound = nonnegative(readtext(fullfile(level,limitFile)));
                % Common v1 PAGE_COUNTER_MAX unlimited sentinel.
                if ~v2 && bound>=2^60, bound=NaN; end
                used = nonnegative(readtext(fullfile(level,usageFile)));
                mem.cgroupLimitBytes = min_known([mem.cgroupLimitBytes bound]);
                if isfinite(bound) && isfinite(used)
                    mem.cgroupHeadroomBytes = min_known([mem.cgroupHeadroomBytes max(0,bound-used)]);
                end
            end
            if useSet
                if v2, setFile = 'cpuset.cpus.effective'; else, setFile = 'cpuset.effective_cpus'; end
                cpus = strtrim(readtext(fullfile(level,setFile)));
                if isempty(cpus), cpus = strtrim(readtext(fullfile(level,'cpuset.cpus'))); end
                [setCount,setList] = cpu_list(cpus);
                if isfinite(setCount) && (isnan(cpu.affinityThreads) || setCount < cpu.affinityThreads)
                    cpu.affinityThreads = setCount; cpu.affinityList = setList;
                end
            end
            if strcmp(level,point), break; end
            level = fileparts(level);
        end
    end
end
end

function [cpu,mem,reasons] = mac_hardware(cpu,mem)
% Query macOS system and memory counters, retaining diagnostics when local tools
% cannot determine resource availability.
cpu.model = run({'sysctl','-n','machdep.cpu.brand_string'});
if isempty(cpu.model), cpu.model = run({'sysctl','-n','hw.model'}); end
cpu.logicalThreads = positive(run({'sysctl','-n','hw.logicalcpu'}));
cpu.physicalCores = positive(run({'sysctl','-n','hw.physicalcpu'}));
cpu.sockets = positive(run({'sysctl','-n','hw.packages'}));
if mod(cpu.physicalCores,cpu.sockets)==0
    cpu.coresPerSocket = cpu.physicalCores/cpu.sockets;
    cpu.coreCountsBySocket = repmat(cpu.coresPerSocket,1,cpu.sockets);
end
if mod(cpu.logicalThreads,cpu.physicalCores)==0
    cpu.threadsPerCore = cpu.logicalThreads/cpu.physicalCores;
end
cpu.clockMHz = positive(run({'sysctl','-n','hw.cpufrequency'}))/1e6;
cpu.maxClockMHz = positive(run({'sysctl','-n','hw.cpufrequency_max'}))/1e6;
features = run({'sysctl','-n','machdep.cpu.features','machdep.cpu.leaf7_features'});
if ~isempty(features), cpu.isa = regexp(lower(features),'\S+','match'); end
if isempty(cpu.isa)
    optional = run({'sysctl','hw.optional'});
    tokens = regexp(optional,'(?m)^hw\.optional\.(\S+): 1\s*$','tokens');
    cpu.isa = cellfun(@(t) t{1},tokens,'UniformOutput',false);
end
mem.totalBytes = positive(run({'sysctl','-n','hw.memsize'}));
vm = run({'vm_stat'}); page = regexp(vm,'page size of (\d+) bytes','tokens','once');
if ~isempty(page)
    free = regexp(vm,'(?m)^Pages free:\s*(\d+)','tokens','once');
    inactive = regexp(vm,'(?m)^Pages inactive:\s*(\d+)','tokens','once');
    if ~isempty(free) && ~isempty(inactive)
        mem.hostAvailableBytes = (str2double(free{1})+str2double(inactive{1}))*str2double(page{1});
        mem.availabilitySource = 'vm_stat free + inactive (estimate)';
    end
end
reasons = {};
if positive(run({'sysctl','-n','kern.hv_vmm_present'}))==1, reasons = {'virtual machine'}; end
end

function [cpu,mem,reasons] = windows_hardware(cpu,mem)
% Read Windows host and process data through its resource probe and normalize results
% to the common CPU and memory record.
reasons = {}; pid = NaN;
if exist('OCTAVE_VERSION','builtin'), pid = getpid();
else, try, pid = feature('getpid'); catch, end, end
if ~isfinite(pid), return; end
% Use CIM counters rather than environment CPU counts, which may represent a
% single processor group. The group's affinity mask is useful only up to 64.
probe = fullfile(fileparts(mfilename('fullpath')),'nf_resource_windows.ps1');
raw = run({'powershell.exe','-NoLogo','-NoProfile','-NonInteractive','-ExecutionPolicy', ...
    'RemoteSigned','-File',probe,'-TargetPid',sprintf('%d',pid)},15);
if isempty(raw), return; end
try, w = jsondecode(raw); catch, return; end
cpu.model = strtrim(w.model);
if iscell(w.isa), cpu.isa = w.isa(:).'; elseif ischar(w.isa), cpu.isa = {w.isa}; end
if isequal(w.inJob,true), reasons{end+1} = 'Windows Job Object (limits unverified)'; end
cores = double(w.cores(:).'); threads = double(w.threads(:).');
if ~isempty(cores) && all(cores>0)
    cpu.sockets = numel(cores); cpu.coreCountsBySocket = cores;
    cpu.coresPerSocket = uniform(cores); cpu.physicalCores = sum(cores);
end
if ~isempty(threads) && all(threads>0)
    cpu.logicalThreads = sum(threads);
    if numel(cores)==numel(threads) && all(cores>0) && all(mod(threads,cores)==0)
        cpu.threadsPerCore = uniform(threads./cores);
    end
end
if cpu.logicalThreads<=64 && ischar(w.affinity) && ~isempty(w.affinity)
    cpu.affinityThreads = sum(w.affinity=='1');
    if cpu.affinityThreads==0, cpu.affinityThreads=NaN; end
elseif cpu.logicalThreads>64
    reasons{end+1} = 'Windows processor-group affinity unverified';
end
cpu.clockMHz = positive(w.clock); cpu.maxClockMHz = positive(w.maxclock);
mem.totalBytes = positive(w.total)*1024; mem.hostAvailableBytes = nonnegative(w.free)*1024;
mem.availabilitySource = 'Win32_OperatingSystem FreePhysicalMemory';
if ischar(w.machine) && ~isempty(regexpi(w.machine,'virtual|vmware|kvm|qemu','once'))
    reasons{end+1} = 'virtual machine';
end
end

function txt = readtext(path)
% Read a text counter file when available. An empty result lets discovery continue
% with other sources of evidence.
txt = ''; fid = fopen(path,'rb');
if fid<0, return; end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
txt = char(fread(fid,inf,'*uint8').');
end

function txt = run(args,timeout)
% Execute a bounded system probe and return its text only when the command succeeds.
if nargin<2, timeout = 3; end
[status,txt] = nf_resource_command(args,timeout,2^20);
if status~=0, txt=''; else, txt=strtrim(txt); end
end

function value = line_field(s,key)
% Retrieve the value paired with a named key from a multiline system information
% record.
v = regexp(s,['(?m)^' key '[ \t]*:[ \t]*([^\r\n]*)'],'tokens','once');
if isempty(v), value = ''; else, value = strtrim(v{1}); end
end

function value = field_number(s,key)
% Convert a named numeric field from a text record to a scalar observation.
value = str2double(line_field(s,key));
end

function bytes = kib(s,key)
% Convert Linux memory counters reported in KiB to bytes for comparison with other
% resource budgets.
v = regexp(line_field(s,key),'^(\d+)\s+kB$','tokens','once');
if isempty(v), bytes = NaN; else, bytes = str2double(v{1})*1024; end
end

function out = uniform(v)
% Require a single common value across observations before reporting a uniform
% topology field.
if ~isempty(v) && all(v==v(1)), out = v(1); else, out = NaN; end
end

function v = nonnegative(s)
% Parse a finite nonnegative resource count and return NaN for unavailable or invalid
% readings.
if ischar(s), v = str2double(strtrim(s)); else, v = double(s); end
if ~isscalar(v) || ~isfinite(v) || v<0, v = NaN; end
end

function v = positive(s)
% Parse a positive resource count while keeping zero or missing values unavailable.
v = nonnegative(s); if v==0, v=NaN; end
end

function v = min_known(x)
% Return the tightest known finite capacity across observations, retaining an unknown
% result when no capacity is available.
x = x(isfinite(x));
if isempty(x), v = NaN; else, v = min(x); end
end

function path = mount_path(path)
% Decode proc mount-table escape sequences before looking up a controller path.
path = strrep(path,'\040',' '); path = strrep(path,'\011',char(9));
path = strrep(path,'\134','\');
end

function n = allocation_node_cpus(text,nodeID)
% sbatch can encode a heterogeneous allocation, e.g. 72(x2),36.
%
% Decode the entry for the requested node in Slurm's compressed CPU-count string.
n = NaN;
if isempty(regexp(text,'^\d+(\(x\d+\))?(,\d+(\(x\d+\))?)*$','once')), return; end
pieces = strsplit(text,','); ordinal = nonnegative(nodeID);
if numel(pieces)>1 && isnan(ordinal), return; end
if isnan(ordinal), ordinal = 0; end
for i = 1:numel(pieces)
    counts = regexp(pieces{i},'\d+','match');
    cpus = positive(counts{1}); repeats = 1;
    if numel(counts)==2, repeats = positive(counts{2}); end
    if ordinal<repeats, n = cpus; return; end
    ordinal = ordinal-repeats;
end
end

function [count,list] = cpu_list(text)
% Parse a Linux CPU range list into its logical IDs and count so affinity can
% constrain the usable CPU set.
list = strtrim(text); count = NaN;
if isempty(regexp(list,'^\d+(-\d+)?(,\d+(-\d+)?)*$','once')), list=''; return; end
ranges = strsplit(list,','); n = 0; previous = -1;
for j = 1:numel(ranges)
    ids = str2double(strsplit(ranges{j},'-'));
    if ids(1)<=previous || ids(end)<ids(1), list=''; return; end
    n = n+ids(end)-ids(1)+1; previous = ids(end);
end
count = n;
end
