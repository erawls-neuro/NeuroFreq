function test_nf_resource_calibrate()
% Check real CPU timings without activating vendor libraries, allocating large jobs,
% or consuming the scientific analysis RNG. Hardware is tested independently.
%
% Check measurement records and correctness flags, RNG preservation, and behavior when
% the supplied inventory cannot support a CPU case.
policy = struct('useAccelerators',false,'disabledDevices',{{}},'memoryFraction',0.8);
before = rng;
c = nf_resource_calibrate(struct(),policy);
after = rng;
assert(isequal(before,after));
rows = c.measurements(strcmp({c.measurements.id},'cpu'));
assert(numel(rows)==18 && all([rows.correct]) && all(isfinite([rows.seconds]) & [rows.seconds]>0));
for precision = {'single','double'}
    copy = rows(strcmp({rows.precision},precision{1}) & strcmp({rows.operation},'copy'));
    gemm = rows(strcmp({rows.precision},precision{1}) & strcmp({rows.operation},'gemm'));
    assert(isequal(sort([copy.n]),[4096 65536 1048576]) && all([copy.byteCopy]));
    assert(isequal(sort([gemm.n]),[32 96 256]) && ~any([gemm.byteCopy]));
    f=rows(strcmp({rows.precision},precision{1}) & strcmp({rows.operation},'fft'));
    assert(isequal(sort([f.n]),[256 1000 4096]) && all([f.complex]) && all([f.dimension]==1));
    assert(all(arrayfun(@(r) isequal(r.shape,[r.n 8]),f)));
end
% Compare across complete signatures, and never use FFT rows for another
% shape, axis, real input, unmeasured length or a stale planner setting.
inv=struct('host',struct('name','fixture'),'cpu',struct('model','fixture'), ...
    'memory',struct('availableBytes',1e9),'gpus',struct([]));
cfg=struct('inventory',inv,'calibration',c,'policy',policy);
j=struct('operation','fft','precision','single','n',1000,'workingBytes',1, ...
    'shape',[1000 8],'dimension',1,'complex',true);
x=nf_resource_select(cfg,j,inv);
assert(strcmp(x.status,'estimated') && strcmp(x.id,'cpu') && x.estimatedSeconds>0);
assert(x.workingBytes==2*1000*8*8 && x.largestAllocationBytes==1000*8*8);
v=j; v.n=512; v.shape=[512 8]; x=nf_resource_select(cfg,v,inv); assert(isnan(x.estimatedSeconds));
v=j; v.complex=false; x=nf_resource_select(cfg,v,inv); assert(isnan(x.estimatedSeconds));
v=j; v.shape=[1000 7]; x=nf_resource_select(cfg,v,inv); assert(isnan(x.estimatedSeconds));
v=j; v.dimension=2; x=nf_resource_select(cfg,v,inv); assert(isnan(x.estimatedSeconds));
cfg.calibration.fftContext.planner='unmatched'; x=nf_resource_select(cfg,j,inv); assert(isnan(x.estimatedSeconds));
policy.disabledDevices = {'cpu'};
c = nf_resource_calibrate(struct(),policy);
assert(~any(strcmp({c.measurements.id},'cpu')));
end
