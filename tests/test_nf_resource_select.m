function test_nf_resource_select()
% Deterministic, offline selection fixtures. GPU figures here are synthetic.
%
% Check how precision, memory, device identity and calibration evidence affect
% provider eligibility and estimated time.
p = struct('worker','','disabledDevices',{{}},'memoryFraction',0.8);
g = struct('id','fixture:gpu','name','fixture','backend','opencl','usable',true, ...
    'uuid','00112233-4455-6677-8899-aabbccddeeff','memoryDomain','device','fp64',true,'freeBytes',1e9,'maxAllocationBytes',5e8,'driver','pinned');
inv = struct('host',struct('name','fixture'),'cpu',struct('model','fixture'), ...
    'memory',struct('availableBytes',2e9),'gpus',g);
inv.workerKey='synthetic exact worker and source identity';
cal = struct('runtime',version,'architecture',computer,'workerKey',inv.workerKey);
cal.threadEnvironment = {getenv('OMP_NUM_THREADS'),getenv('OPENBLAS_NUM_THREADS'),getenv('MKL_NUM_THREADS')};
row = struct('id','cpu','operation','gemm','precision','single','n',32, ...
    'seconds',4,'correct',true,'scope','host-to-host','repetitions',5,'byteCopy',false);
rows=repmat(row,4,1); rows(2).n=96; rows(2).seconds=20;
rows(3).id=g.id; rows(3).seconds=1; rows(4).id=g.id; rows(4).n=96; rows(4).seconds=6;
cal.measurements=rows;
cfg=struct('policy',p,'inventory',inv,'calibration',cal);
j=struct('operation','gemm','precision','single','n',32,'workingBytes',1e6,'requireBitwise',false);
x=nf_resource_select(cfg,j,inv);
assert(strcmp(x.id,g.id) && strcmp(x.status,'estimated') && x.estimatedSeconds==1);
special=j; special.complex=true; x=nf_resource_select(cfg,special,inv); assert(strcmp(x.status,'cpu-reference') && isnan(x.estimatedSeconds));
special=j; special.residency='device-resident'; x=nf_resource_select(cfg,special,inv); assert(strcmp(x.status,'cpu-reference') && isnan(x.estimatedSeconds));
if exist('hnf_arithmetic_scope','file')==2
    prior=hnf_arithmetic_enabled();
    [~,guard]=hnf_arithmetic_scope({'arithmetic','standard'}); %#ok<ASGLU>
    x=nf_resource_select(cfg,j,inv); assert(strcmp(x.arithmetic,'standard'));
    explicit=j; explicit.arithmetic='robust'; x=nf_resource_select(cfg,explicit,inv);
    assert(strcmp(x.arithmetic,'robust') && ~hnf_arithmetic_enabled());
    clear guard
    assert(hnf_arithmetic_enabled()==prior);
end
% Changing either part of the calibration identity blocks earlier timings.
live=inv; live.workerKey='same worker / updated kernel source'; x=nf_resource_select(cfg,j,live); assert(strcmp(x.id,'cpu'));
live=inv; live.gpus.uuid='other physical adapter'; x=nf_resource_select(cfg,j,live); assert(strcmp(x.id,'cpu'));
weak=inv; weak.gpus.id='opencl-model-abcd-2'; weak.gpus.uuid=''; weak.gpus.pciBusId='';
tmp=cfg; tmp.inventory=weak;
for k=3:4, tmp.calibration.measurements(k).id=weak.gpus.id; end
x=nf_resource_select(tmp,j,weak); assert(strcmp(x.id,'cpu') && x.candidates(2).fits);
% Two pools for host-to-host transfer share a single underlying RAM budget.
shared=inv; shared.gpus.memoryDomain='shared'; shared.memory.availableBytes=24576;
sharedJob=j; sharedJob.workingBytes=3*32*32*4; x=nf_resource_select(cfg,sharedJob,shared);
assert(x.candidates(1).fits && ~x.candidates(2).fits && x.candidates(2).workingBytes==6*32*32*4);
assert(strcmp(x.candidates(2).capacityStatus,'insufficient'));
shared.gpus.freeBytes=NaN; x=nf_resource_select(cfg,sharedJob,shared); assert(~x.candidates(2).fits);
j.n=48; x=nf_resource_select(cfg,j,inv); assert(x.estimatedSeconds>1 && x.estimatedSeconds<6);
j.n=120; x=nf_resource_select(cfg,j,inv); assert(strcmp(x.id,'cpu') && isnan(x.estimatedSeconds));
j.n=32; j.requireBitwise=true; x=nf_resource_select(cfg,j,inv); assert(strcmp(x.id,'cpu'));
j.requireBitwise=false; j.arithmetic='standard'; x=nf_resource_select(cfg,j,inv); assert(strcmp(x.arithmetic,'standard'));
j.accumulatorPrecision='double'; x=nf_resource_select(cfg,j,inv); assert(strcmp(x.status,'cpu-reference') && strcmp(x.accumulatorPrecision,'double'));
j=rmfield(j,'accumulatorPrecision'); j.precision='double'; x=nf_resource_select(cfg,j,inv);
assert(strcmp(x.status,'cpu-reference') && strcmp(x.id,'cpu'));
j.precision='single'; live=inv; live.gpus.freeBytes=NaN; x=nf_resource_select(cfg,j,live);
assert(strcmp(x.id,'cpu') && ~x.candidates(2).fits);
live=inv; live.gpus.driver='different'; x=nf_resource_select(cfg,j,live); assert(strcmp(x.id,'cpu'));
live=inv; live.gpus.maxAllocationBytes=4096; x=nf_resource_select(cfg,j,live); assert(strcmp(x.id,'cpu'));
live=inv; live.memory.availableBytes=1024; x=nf_resource_select(cfg,j,live); assert(strcmp(x.status,'indeterminate'));
cfg.policy.disabledDevices = {g.id}; x=nf_resource_select(cfg,j,inv); assert(strcmp(x.id,'cpu'));
cfg.policy.disabledDevices = {}; cfg.calibration.measurements(3).correct=false;
x=nf_resource_select(cfg,j,inv); assert(strcmp(x.id,'cpu'));
j.operation='tfce'; x=nf_resource_select(cfg,j,inv); assert(strcmp(x.status,'cpu-reference') && isnan(x.estimatedSeconds));
% A Metal working-set allowance can support planning when free VRAM is unknown.
% Shared host staging, the single-buffer ceiling and the master policy still apply.
metal=inv; metal.gpus.id='metal-registry-a2'; metal.gpus.backend='metal';
metal.gpus.idSource='registry-id'; metal.gpus.uuid=''; metal.gpus.memoryDomain='shared';
metal.gpus.freeBytes=NaN; metal.gpus.recommendedAvailableBytes=1e6; mcfg=cfg; mcfg.inventory=metal;
mr=rows; [mr(3:4).id]=deal(metal.gpus.id); mcfg.calibration.measurements=mr;
mj=struct('operation','gemm','precision','single','n',32,'workingBytes',3*32^2*4,'requireBitwise',false);
x=nf_resource_select(mcfg,mj,metal); c=x.candidates(2);
assert(strcmp(x.id,metal.gpus.id) && c.fits && isnan(c.availableBytes) && c.recommendedAvailableBytes==1e6);
assert(c.hostWorkingBytes==2*c.deviceWorkingBytes && c.deviceBudgetBytes==8e5);
limited=metal; limited.memory.availableBytes=30000; x=nf_resource_select(mcfg,mj,limited);
assert(~x.candidates(2).fits && strcmp(x.candidates(2).capacityStatus,'insufficient'));
limited=metal; limited.gpus.maxAllocationBytes=NaN; x=nf_resource_select(mcfg,mj,limited);
assert(~x.candidates(2).fits && strcmp(x.candidates(2).capacityStatus,'unknown'));
mcfg.policy.useAccelerators=false; x=nf_resource_select(mcfg,mj,metal);
assert(strcmp(x.id,'cpu') && ~x.candidates(2).eligible);
% With three measured points choose the two neighboring sizes only.
j=struct('operation','gemm','precision','single','n',128,'workingBytes',1e6,'requireBitwise',false);
rows(3).correct=true; extended=rows;
extended(5)=rows(2); extended(5).n=256; extended(5).seconds=32;
extended(6)=rows(4); extended(6).n=256; extended(6).seconds=16;
cfg.calibration.measurements=extended; x=nf_resource_select(cfg,j,inv);
assert(strcmp(x.id,g.id) && isequal(x.candidates(2).measurementSizes,[96 256]));
% A large real matrix may fit on the device despite no timing evidence at its size.
j.operation='gemm'; j.precision='single'; j.n=4096; j.workingBytes=3*4*4096^2;
j.largestAllocationBytes=4*4096^2; j.requireBitwise=false; cfg.calibration.measurements=rows;
x=nf_resource_select(cfg,j,inv); assert(strcmp(x.status,'cpu-reference') && isnan(x.estimatedSeconds));
assert(x.candidates(2).fits && strcmp(x.candidates(2).capacityStatus,'fits'));
live=inv; live.gpus.freeBytes=1e7; x=nf_resource_select(cfg,j,live);
assert(strcmp(x.candidates(2).capacityStatus,'insufficient'));
% Copy is eligible for bitwise planning when the measured provider physically moves bytes.
j=struct('operation','copy','precision','single','n',4096,'workingBytes',65536);
for k=1:4
    rows(k).operation='copy'; rows(k).byteCopy=true;
    if mod(k,2), rows(k).n=4096; else, rows(k).n=65536; end
end
cfg.calibration.measurements=rows;
x=nf_resource_select(cfg,j,inv); assert(x.requireBitwise && strcmp(x.id,g.id));
cfg.calibration.measurements(3).byteCopy=false;
x=nf_resource_select(cfg,j,inv); assert(strcmp(x.id,'cpu'));
folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
entry=fullfile(folder,'worker.fixture'); putbytes(entry,[1 2 3 4]);
oldPath=path; restore=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'private'));
first=nf_resource_worker_key(entry);
assert(strncmp(first,'9f64a747e1b97f131fabb6b447296c9b6f0201e79fb3c5356e6c77e89b6a806a/',65));
cfg.calibration.measurements(3).byteCopy=true; cfg.calibration.workerKey=first;
snap=inv; snap.workerPath=entry; x=nf_resource_select(cfg,j,snap); assert(strcmp(x.id,g.id));
putbytes(entry,[4 3 2 1]);
assert(~strcmp(nf_resource_worker_key(entry),first));
x=nf_resource_select(cfg,j,snap); assert(strcmp(x.id,'cpu'));

end

function putbytes(filename,bytes)
% Write fixed bytes so the synthetic worker identity changes reproducibly when the
% fixture requests it.
fid=fopen(filename,'wb'); assert(fid>=0); clean=onCleanup(@() fclose(fid)); %#ok<NASGU>
assert(fwrite(fid,uint8(bytes),'uint8')==numel(bytes));
end
