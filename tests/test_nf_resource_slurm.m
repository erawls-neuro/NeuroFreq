function test_nf_resource_slurm()
% Synthetic whole-node, namespace, mixed-card and parser invariants.
%
% Check node and GRES fragments against synthetic whole-node data, including cases
% where only commented suggestions may be published.
n = struct('host',struct('name','lab01','os','Linux','inventoryComplete',true, ...
    'inAllocation',false), 'cpu',struct('sockets',1,'coresPerSocket',8, ...
    'threadsPerCore',2,'physicalCores',8,'logicalThreads',16), ...
    'memory',struct('totalBytes',32*2^30,'availableBytes',2^30), ...
    'gpuInventoryComplete',true,'gpus',struct([]));
[s,g,d] = nf_resource_slurm(n,'NodeName','nf01','RealMemoryMiB',30000);
assert(d.ready && has(s,'NodeName=nf01 NodeHostname=lab01') && has(s,'RealMemory=30000'));
assert(~has(s,'Gres=') && has(g,'#'));
reject(n,'RealMemoryMiB',50000);
reject(n,'NodeName',sprintf('bad\nNodeName=fake'));
x=n; x.host.inAllocation=true; reject(x);
x=n; x.host.inventoryComplete=false; reject(x,'CpuOnly',true);
x=n; x.host.os='Windows'; reject(x);
x=n; x.cpu.threadsPerCore=NaN; reject(x);
x=n; x.cpu.logicalThreads=8; reject(x);
x=n; x.gpuInventoryComplete=false; reject(x);
[~,~,d]=nf_resource_slurm(x,'CpuOnly',true); assert(d.ready && ~isempty(d.diagnostics));

u1='aaaaaaaa-aaaa-4aaa-8aaa-aaaaaaaaaa01';
u2='aaaaaaaa-aaaa-4aaa-8aaa-aaaaaaaaaa02';
a=struct('id','opencl-0','uuid',u1,'pciBusId','00000000:11:00.0','name','Tesla P4', ...
    'vendor','NVIDIA Corporation','slurmType','p4');
x=n; x.gpus=[a a a]; x.gpus(2).uuid=''; x.gpus(2).id='matlab-1';
x.gpus(3).uuid=u2; x.gpus(3).pciBusId='0000:14:00.0'; x.gpus(3).slurmType='a100'; x.gpus(3).name='NVIDIA A100-SXM4-40GB';
[s,g,d]=nf_resource_slurm(x,'AutoDetect','nvml');
assert(d.ready && has(s,'gpu:p4:1') && has(s,'gpu:a100:1') && has(g,'NodeName=lab01 AutoDetect=nvml'));
% Two software providers for each board must never double the physical GRES.
multi=x;multi.providers=[a a a a];
[s2,g2,d2]=nf_resource_slurm(multi,'AutoDetect','nvml');
assert(d2.ready && strcmp(s,s2) && strcmp(g,g2));
% Unrestricted hardware inventory can suggest typed counts before Slurm is installed.
draft=x; [draft.gpus.slurmType]=deal('');
[s,g,d]=nf_resource_slurm(draft);
assert(~d.ready && d.hasCandidate && has(s,'# NodeName=lab01 CPUs=16') && has(s,'RealMemory=32768'));
assert(has(s,'Gres=gpu:tesla_p4:1,gpu:nvidia_a100-sxm4-40gb:1') && g(1)=='#' && ~has(g,'/dev/'));
draft.host.inAllocation=true;
[s,~,d]=nf_resource_slurm(draft); assert(~d.ready && ~d.hasCandidate && ~has(s,'NodeName='));
draft.host.inAllocation=false; [draft.gpus.name]=deal('GPU 0');
[s,~,d]=nf_resource_slurm(draft); assert(~d.hasCandidate && ~has(s,'NodeName='));
reject(x); % inventory alone cannot establish which Slurm plugin is available
y=x; y.gpus(2).uuid=u2; reject(y,'AutoDetect','nvml');
y=x; y.gpus(1).uuid=['MIG-' u1]; reject(y,'AutoDetect','nvml');
y=x; y.gpus(2).pciBusId=''; reject(y,'AutoDetect','nvml');
y=x; y.gpus=y.gpus([1 3]); y.gpus(1).uuid=''; y.gpus(2).pciBusId=''; reject(y,'AutoDetect','nvml');
y=x; y.gpus(3).slurmType=''; reject(y,'AutoDetect','nvml');
y=x; y.gpus(3).vendor='AMD'; reject(y,'AutoDetect','nvml');
map(1)=struct('id',['GPU-' u1],'type','p4','files',{{'/dev/nvidia6'}});
map(2)=struct('id','0000:14:00.0','type','mi210','files',{{'/dev/dri/card3','/dev/dri/renderD131'}});
[s,g,d]=nf_resource_slurm(y,'DeviceMap',map);
assert(d.ready && has(s,'Gres=gpu:p4:1,gpu:mi210:1') && has(g,'AutoDetect=off'));
assert(has(g,'File=/dev/nvidia6') && has(g,'MultipleFiles=/dev/dri/card3,/dev/dri/renderD131') && has(g,'Flags=amd_gpu_env'));
reject(y,'DeviceMap',map,'AutoDetect','nvml');
reject(y,'DeviceMap',map(1));
bad=map; bad(2).files={'/dev/nvidia6'}; reject(y,'DeviceMap',bad);
bad=map; bad(1).id='opencl-0'; reject(y,'DeviceMap',bad);

raw=sprintf(['NodeName=lab01 CPUs=16 Boards=1 SocketsPerBoard=1 CoresPerSocket=8 ThreadsPerCore=2 ' ...
    'RealMemory=32000 Gres=gpu:tesla_p4:1,gpu:nvidia_a100:1\n' ...
    'Found gpu:tesla_p4:1 with Autodetect=nvml (Substring of gpu name may be used instead)\nUpTime=1\n']);
x.host.slurmdOutput=raw;
[s,g,d]=nf_resource_slurm(x);
assert(d.ready && strcmp(d.source,'slurmd -C') && has(s,'RealMemory=32000') && ~has(s,'UpTime'));
assert(has(s,'Gres=gpu:tesla_p4:1,gpu:nvidia_a100:1') && has(g,'AutoDetect=nvml'));
[s,~,d]=nf_resource_slurm(x,'SlurmdOutput',strtok(raw,char(10)));
assert(~d.ready && d.hasCandidate && has(s,'# NodeName=lab01') && has(s,'Gres=gpu:tesla_p4:1,gpu:nvidia_a100:1'));
for option={'l3cache_as_socket','numa_node_as_socket'}
    input=strrep(raw,'RealMemory=32000',['Parameters=' option{1} ' RealMemory=32000']);
    [sc,gc,info]=nf_resource_slurm(x,'SlurmdOutput',input);
    assert(info.ready && has(sc,['Parameters=' option{1}]) && has(sc,'gpu:tesla_p4:1') && has(gc,'AutoDetect=nvml'));
end
for unsupported={'custom_as_socket','l3cache_as_socket,numa_node_as_socket','allow_ecores,numa_node_as_socket','','invalid=1'}
    reject(x,'SlurmdOutput',strrep(raw,'RealMemory=32000',['Parameters=' unsupported{1} ' RealMemory=32000']));
end
reject(x,'SlurmdOutput',strrep(raw,'RealMemory=32000','SlurmdParameters=l3cache_as_socket RealMemory=32000'));
reject(x,'SlurmdOutput',strrep(raw,'RealMemory=32000','Parameters = l3cache_as_socket RealMemory=32000'));
reject(x,'SlurmdOutput',strrep(raw,'RealMemory=32000','Parameters=l3cache_as_socket Parameters=l3cache_as_socket RealMemory=32000'));
reject(x,'SlurmdOutput',strrep(raw,'lab01','other'));
reject(x,'SlurmdOutput',[sprintf('hwloc: failed to find topology\n') raw]);
reject(x,'SlurmdOutput',[sprintf('System GPU detection failed\n') raw]);
y=x; y.gpus=struct([]); reject(y);
reject(x,'SlurmdOutput',strrep(raw,'tesla_p4:1','tesla_p4:2'));
reject(x,'SlurmdOutput',strrep(raw,'gpu:tesla_p4:1','nic:site:1'));
reject(x,'SlurmdOutput',strrep(raw,'CPUs=16','CPUs=32'));
x.host.inAllocation=true; reject(x);
x=n; x.gpuInventoryComplete=false; x.host.slurmdOutput=strtok(raw,char(10));
x.host.slurmdOutput=regexprep(x.host.slurmdOutput,' Gres=.*','');
[s,~,d]=nf_resource_slurm(x); assert(d.ready && ~has(s,'Gres=') && ~isempty(d.diagnostics));
x.host.slurmdOutput=[x.host.slurmdOutput ' Parameters=numa_node_as_socket'];
[s,~,d]=nf_resource_slurm(x);
assert(d.ready && has(s,'Parameters=numa_node_as_socket') && ~has(s,'Gres='));
reject(x,'SlurmdOutput',[x.host.slurmdOutput ',unknown_topology']);
end

function reject(n,varargin)
% Verify the supplied inventory or mapping cannot be promoted to an active GPU
% declaration.
[s,g,d]=nf_resource_slurm(n,varargin{:});
assert(~d.ready && ~isempty(d.diagnostics) && s(1)=='#' && g(1)=='#');
end
function ok=has(value,fragment)
% Return whether a generated fragment contains the literal scheduler token required by
% the fixture.
ok=~isempty(strfind(value,fragment));
end
