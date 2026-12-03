function test_nf_resource_host()
% Live smoke and deterministic Linux procfs/cgroup/scheduler fixtures.
%
% Compare host and process resources under synthetic controller limits, CPU affinities
% and node allocations.
base = fileparts(fileparts(mfilename('fullpath')));
originalPath = path;
restorePath = onCleanup(@() path(originalPath)); %#ok<NASGU>
addpath(fullfile(base,'private'));
[c,m,h] = nf_resource_host();
assert(ischar(h.os) && ischar(h.arch) && islogical(h.inventoryComplete));
assert(isnan(c.availableThreads) || c.availableThreads>=1);
assert(isnan(m.availableBytes) || isnan(m.totalBytes) || ...
    (m.availableBytes>=0 && m.availableBytes<=m.totalBytes));
if ~strcmp(h.os,'Linux'), return; end
envKeys = {'SLURM_JOB_ID','SLURM_JOBID','SLURM_STEP_ID','SLURM_CPUS_ON_NODE', ...
    'SLURM_CPUS_PER_TASK','SLURM_NTASKS','SLURM_PROCID','SLURM_MEM_PER_NODE','SLURM_MEM_PER_CPU', ...
    'SLURM_MEM_PER_GPU','SLURM_GPUS_ON_NODE','SLURM_JOB_CPUS_PER_NODE','SLURM_NODEID'};
saved = cellfun(@getenv,envKeys,'UniformOutput',false);
restoreEnvironment = onCleanup(@() put_environment(envKeys,saved)); %#ok<NASGU>
put_environment(envKeys,repmat({''},size(envKeys)));
fixture = tempname; mkdir(fixture);
cleanFixture = onCleanup(@() rmdir(fixture,'s')); %#ok<NASGU>
mkdir(fullfile(fixture,'self')); mkdir(fullfile(fixture,'sys','kernel'));
write(fixture,'sys/kernel/hostname','fixture01');
blocks = '';
for i = 0:7
    blocks = [blocks sprintf(['processor : %d\nmodel name : fixture\nphysical id : %d\n' ...
        'core id : %d\nflags : sse2 avx2\n\n'],i,floor(i/4),floor(mod(i,4)/2))]; %#ok<AGROW>
end
write(fixture,'cpuinfo',blocks);
write(fixture,'meminfo',sprintf('MemTotal: 16384 kB\nMemAvailable: 10000 kB\n'));
write(fixture,'self/status',sprintf('Cpus_allowed_list:\t0-5\nVmSize: 8 kB\n'));
write(fixture,'self/limits','Max address space    unlimited   unlimited   bytes');
mount = fullfile(fixture,'cgroup mount');
leaf = fullfile(mount,'child'); mkdir(leaf);
% /parent is the mount root in the host hierarchy. Capture mountinfo escaping.
mountEscaped = strrep(mount,' ','\040');
write(fixture,'self/cgroup',sprintf('0::/parent/child\n'));
write(fixture,'self/mountinfo',sprintf('42 33 0:1 /parent %s rw - cgroup2 cgroup rw\n',mountEscaped));
write(mount,'cpu.max','250000 100000'); write(leaf,'cpu.max','max 100000');
write(leaf,'cpuset.cpus.effective','0-3');
write(mount,'memory.max','1000000'); write(mount,'memory.current','900000');
write(leaf,'memory.max','400000'); write(leaf,'memory.current','100000');
[c,m,h] = nf_resource_host(fixture);
assert(c.sockets==2 && c.coresPerSocket==2 && c.threadsPerCore==2);
assert(c.physicalCores==4 && c.logicalThreads==8 && c.affinityThreads==4);
assert(c.quotaCPUs==2.5 && c.availableThreads==2 && ~h.inventoryComplete);
assert(m.totalBytes==16384*1024 && m.cgroupLimitBytes==400000);
assert(m.cgroupHeadroomBytes==100000 && m.availableBytes==100000);
write(mount,'memory.current','1100000');
[~,m] = nf_resource_host(fixture); assert(m.availableBytes==0);
% A mid-session allocation change must also be seen by the dispatch fast path.
[cachedCpu,liveMemory]=nf_resource_host(fixture,struct('host',h,'cpu',c));
assert(liveMemory.availableBytes==0 && isequaln(cachedCpu,c));
% v1 mounts with independent memberships and a hierarchical memory limit.
cm = fullfile(fixture,'cpu'); mm = fullfile(fixture,'memory');
mkdir(fullfile(cm,'task')); mkdir(fullfile(mm,'job'));
write(fixture,'self/cgroup',sprintf('2:cpu,cpuacct:/task\n3:memory:/job\n'));
write(fixture,'self/mountinfo',sprintf(['8 7 0:2 / %s rw - cgroup cgroup rw,cpu,cpuacct\n' ...
    '9 7 0:3 / %s rw - cgroup cgroup rw,memory\n'],cm,mm));
write(cm,'task/cpu.cfs_quota_us','50000'); write(cm,'task/cpu.cfs_period_us','100000');
write(mm,'memory.limit_in_bytes','9223372036854771712');
write(mm,'job/memory.limit_in_bytes','4194304'); write(mm,'job/memory.usage_in_bytes','1048576');
[c,m] = nf_resource_host(fixture);
assert(c.availableThreads==1 && c.quotaCPUs==0.5);
assert(m.cgroupLimitBytes==4194304 && m.availableBytes==3145728);
% A Slurm cap can be tighter than either physical RAM or its cgroup.
setenv('SLURM_JOB_ID','1234'); setenv('SLURM_CPUS_ON_NODE','4');
setenv('SLURM_CPUS_PER_TASK','2'); setenv('SLURM_MEM_PER_NODE','1');
[c,m,h] = nf_resource_host(fixture);
assert(h.inAllocation && ~h.inventoryComplete && c.schedulerThreads==2);
assert(m.availableBytes==2^20 && m.totalBytes==16384*1024);
setenv('SLURM_MEM_PER_NODE',''); setenv('SLURM_CPUS_ON_NODE','');
setenv('SLURM_CPUS_PER_TASK',''); setenv('SLURM_JOB_CPUS_PER_NODE','8(x2),2');
setenv('SLURM_NODEID','2'); setenv('SLURM_MEM_PER_CPU','1');
[c,m] = nf_resource_host(fixture);
assert(c.schedulerThreads==2 && m.schedulerLimitBytes==2*2^20);
setenv('SLURM_MEM_PER_CPU',''); setenv('SLURM_GPUS_ON_NODE','3'); setenv('SLURM_MEM_PER_GPU','1');
[~,m] = nf_resource_host(fixture);
assert(m.schedulerLimitBytes==3*2^20);
end

function write(root,name,data)
% Populate one simulated procfs or controller file beneath the fixture root.
f = fopen(fullfile(root,name),'w'); assert(f>=0);
guard = onCleanup(@() fclose(f)); %#ok<NASGU>
fwrite(f,data,'char');
end

function put_environment(keys,values)
% Install or restore the named scheduler environment values during resource-limit
% fixtures.
for i = 1:numel(keys), setenv(keys{i},values{i}); end
end
