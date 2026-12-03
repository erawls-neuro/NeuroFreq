function test_nf_resource_select()
% TEST_NF_RESOURCE_SELECT  Check square and rectangular MEX routing from saved evidence.
% Synthetic timings make the expected winner deterministic. One physical card
% has two independent BLAS routes and must still count once in a Slurm export.
p=struct('disabledDevices',{{}},'memoryFraction',0.8,'useAccelerators',true, ...
    'allowNonBitwiseGemm',true,'preferredDevice','');
g=struct('physicalId','board-1','id','cublas-uuid-0123456789abcdef0123456789abcdef', ...
    'uuid','01234567-89ab-cdef-0123-456789abcdef','backend','cublas','name','fixture', ...
    'library','cublas-12.fixture','driver','pinned','memoryDomain','device','fp64',true, ...
    'fp64Known',true,'usable',true,'executionOps',{{'gemm'}},'freeBytes',1e9,'maxAllocationBytes',5e8);
cl=g;cl.id='clblast-uuid-0123456789abcdef0123456789abcdef';cl.backend='clblast';cl.library='CLBlast-fixture';
board=g; board.id=g.physicalId;
inv=struct('host',struct('name','fixture'),'cpu',struct('model','fixture'), ...
    'memory',struct('availableBytes',2e9),'gpus',board,'providers',[g cl],'gatewayKey','fixture-gateway');
d=struct('id',g.id,'operation','gemm','precision','single','family','square','dims',[32 32 32], ...
    'work',32^3,'seconds',1,'cpuSeconds',5,'correct',true);
rows=repmat(d,1,5);rows(2).dims=[96 96 96];rows(2).work=96^3;rows(2).seconds=6;rows(2).cpuSeconds=20;
rows(3:4)=rows(1:2); [rows(3:4).id]=deal(cl.id);rows(3).seconds=3;rows(4).seconds=12;
rows(5).family='tall';rows(5).dims=[96 16 32];rows(5).work=prod(rows(5).dims); rows(5).seconds=0.7;
cal=struct('schemaVersion',2,'runtime',version,'architecture',computer,'dispatch',rows,'gatewayKey',inv.gatewayKey);
cal.threadEnvironment={getenv('OMP_NUM_THREADS'),getenv('OPENBLAS_NUM_THREADS'),getenv('MKL_NUM_THREADS')};
cfg=struct('policy',p,'inventory',inv,'calibration',cal);
job=struct('operation','gemm','precision','single','n',32,'workingBytes',3*32^2*4,'requireBitwise',false);
x=nf_resource_select(cfg,job,inv); assert(strcmp(x.id,g.id) && x.estimatedSeconds==1 && numel(x.candidates)==3);
pref=cfg;pref.policy.preferredDevice=cl.id;x=nf_resource_select(pref,job,inv);assert(strcmp(x.id,cl.id));
pref.calibration.dispatch(3).seconds=8;x=nf_resource_select(pref,job,inv);assert(strcmp(x.id,'cpu'));
q=job;q.n=48;x=nf_resource_select(cfg,q,inv);assert(x.estimatedSeconds>1 && x.estimatedSeconds<6);
q.n=128;x=nf_resource_select(cfg,q,inv);assert(strcmp(x.id,'cpu'));
q=rmfield(job,'n');q.shape=[96 16 32];x=nf_resource_select(cfg,q,inv);assert(x.estimatedSeconds==.7);
q.shape=[16 96 32];x=nf_resource_select(cfg,q,inv);assert(strcmp(x.id,'cpu'));
q=job;q.requireBitwise=true;x=nf_resource_select(cfg,q,inv);assert(strcmp(x.id,'cpu'));
q=job;q.arithmetic='standard';x=nf_resource_select(cfg,q,inv);assert(strcmp(x.arithmetic,'standard'));
for mode={'allowNonBitwiseGemm','useAccelerators'}
    tmp=cfg;tmp.policy.(mode{1})=false;x=nf_resource_select(tmp,job,inv);assert(strcmp(x.id,'cpu'));
end
for field={'complex','residency','accumulatorPrecision','precision','operation'}
    q=job;
    switch field{1}
        case 'complex', q.complex=true;
        case 'residency', q.residency='device-resident';
        case 'accumulatorPrecision', q.accumulatorPrecision='double';
        case 'precision', q.precision='double';
        case 'operation', q.operation='copy'; % old GPU byte-copy timing cannot qualify
    end
    x=nf_resource_select(cfg,q,inv);assert(strcmp(x.id,'cpu'));
end
tmp=cfg;tmp.policy.disabledDevices={g.physicalId};x=nf_resource_select(tmp,job,inv);assert(strcmp(x.id,'cpu'));
tmp=cfg;tmp.calibration.schemaVersion=1;x=nf_resource_select(tmp,job,inv);assert(strcmp(x.id,'cpu'));
changed=inv;changed.gatewayKey='other';x=nf_resource_select(cfg,job,changed);assert(strcmp(x.id,'cpu'));
changed=inv;changed.providers(1).library='different BLAS';x=nf_resource_select(cfg,job,changed);assert(strcmp(x.id,cl.id));
changed=inv;[changed.providers.driver]=deal('updated');x=nf_resource_select(cfg,job,changed);assert(strcmp(x.id,'cpu'));
tmp=cfg;tmp.calibration.dispatch(1).correct=false;x=nf_resource_select(tmp,job,inv);assert(strcmp(x.id,cl.id));
changed=inv;[changed.providers.freeBytes]=deal(NaN);x=nf_resource_select(cfg,job,changed);assert(strcmp(x.id,'cpu') && ~x.candidates(2).fits);
metal=inv; m=g;m.backend='mps';m.id='mps-registry-a2';m.uuid='';m.library='MPS.fixture';m.memoryDomain='shared';
m.freeBytes=NaN;m.recommendedAvailableBytes=1e6;metal.providers=m;tmp=cfg;tmp.inventory=metal;
tmp.calibration.dispatch=rows(1);tmp.calibration.dispatch.id=m.id;
x=nf_resource_select(tmp,job,metal);assert(strcmp(x.id,m.id));
assert(isnan(x.candidates(2).availableBytes) && x.candidates(2).hostWorkingBytes==4*32^2*4);
metal.memory.availableBytes=1e4;x=nf_resource_select(tmp,job,metal);assert(~x.candidates(2).fits);
end
