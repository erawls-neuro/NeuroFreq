function test_nf_compute_vendor(folder,id)
% TEST_NF_COMPUTE_VENDOR  Test numerical qualification, shape and version gates.
% With no arguments, exercise the estimator and precision gate using controlled
% CPU test doubles. With (newTemporaryProfile,providerId), also exercise a real
% installed library through normal NF initialization, ranking and dispatch.
% Only the supplied disposable profile is edited by the latter fixture.
root=fileparts(fileparts(mfilename('fullpath')));
before=path; restore=onCleanup(@() path(before)); %#ok<NASGU>
addpath(root,fullfile(root,'private'),fullfile(root,'helpers','robustarithmetic'));
g=nf_resource_gpu_record();
g.id='fixture'; g.backend='cublas'; g.library='test ABI 1'; g.driver='test driver';
g.executionOps={'gemm'}; g.usable=true; g.fp64Known=true; g.fp64=true;
g.freeBytes=128*2^20; g.totalBytes=g.freeBytes; g.maxAllocationBytes=g.freeBytes; g.memoryDomain='device';
g.uuid='12345678-1234-5678-abcd-123456789abc'; g.pciBusId='0000:03:00.0';
assert(nf_compute_device_matches(g,{'GPU-1234567812345678ABCD123456789abc'}));
assert(nf_compute_device_matches(g,'pci-00000000:03:00.0'));
assert(~nf_compute_device_matches(g,'clblast-uuid-1234567812345678abcd123456789abc'));
p=nf_resource_defaults();
% Input quantization fails the independent mantissa sentinel in each precision
% before the fixture can produce a timing.
[bad,notes]=nf_compute_calibrate(g,@wrong_precision,p,@() [],0,16*2^20);
assert(isempty(bad) && numel(notes)==2);
% Only the two small, distinct site shapes fit this synthetic device. Test
% each precision on host buffers and prove that a failed fresh budget skips
% the costly candidate. This fixture does not claim GPU availability.
g.freeBytes=1024; p.extraGemmShapes=[3 4 5; 3 4 5; 6 5 4; 4096 4096 4096];
multiply=@(~,~,a,b,varargin) a*b;
[site,notes]=nf_compute_calibrate(g,multiply,p,@() [],0,32768);
assert(isempty(notes) && numel(site)==4 && all([site.correct]));
assert(isfinite(nf_compute_estimate(site,g.id,'single',[3 4 5])));
assert(isnan(nf_compute_estimate(site,g.id,'single',[5 4 3])));
[site,notes]=nf_compute_calibrate(g,multiply,p,@() [],0,32768,@() deal(struct('memory',struct('availableBytes',0)),g));
assert(isempty(site) && isempty(notes));
% A zero result in a long, cancelling dot product can fall within the
% traditional elementwise k*epsilon bound yet lose the entire signal.
p.extraGemmShapes=[2 2 20000]; roomy=g; roomy.freeBytes=16*2^20;
[site,notes]=nf_compute_calibrate(g,@drop_long_product,p,@() [],0,32768, ...
    @() deal(struct('memory',struct('availableBytes',16*2^20)),roomy));
assert(numel(site)==2 && ~any([site.correct]) && numel(notes)==2);
rows=struct('id',{'test','test'},'operation','gemm','family','square','precision','single', ...
    'dims',{[32 32 32],[128 128 128]},'work',{32^3,128^3},'correct',true, ...
    'seconds',{.1,.2},'cpuSeconds',{.3,.4});
[gpu,cpu]=nf_compute_estimate(rows,'test','single',[64 64 64]);
assert(gpu>.1 && gpu<.2 && cpu>.3);
assert(isnan(nf_compute_estimate(rows,'test','double',[64 64 64])));
assert(isnan(nf_compute_estimate(rows,'test','single',[8 8 8])));
assert(isnan(nf_compute_estimate(rows,'test','single',[16 256 64])));
rows(2).correct=false; assert(isnan(nf_compute_estimate(rows,'test','single',[32 32 32])));
if nargin==0, return; end
assert(isfolder(folder) && isempty(dir(fullfile(folder,'resource-profile.mat'))),'Supply a fresh disposable profile.');
c=nf_resources('ConfigDir',folder);
hit=find(strcmp(id,{c.inventory.providers.id})); assert(numel(hit)==1,'Expected a unique real vendor MEX provider.');
assert(~isempty(c.calibration.dispatch),'No in-memory GEMM was calibrated.');
rows=c.calibration.dispatch; rows=rows(strcmp(id,{rows.id}) & strcmp('gemm',{rows.operation}));
assert(~isempty(rows) && all([rows.correct]) && all(isfinite([rows.seconds])) && all([rows.mexSeconds]>0));
assert(~isempty(c.vendorRankings));
a=reshape(single(sin(1:1024)),32,32); b=reshape(single(cos(1:1024)),32,32);
[reference,route]=nf_compute('mtimes',a,b); assert(strcmp(route.id,'cpu') && isequal(reference,a*b));
edit_setting(c,'policy.allowNonBitwiseGemm=true;');
% Make this disposable profile rank the (genuinely qualified) MEX ahead of
% the CPU on the selected fixture. This is a routing test, not a speed claim.
saved=load(c.snapshotFile,'record'); original=saved.record; record=original;
for k=1:numel(record.calibration.dispatch)
    record.calibration.dispatch(k).cpuSeconds=1000;
    record.calibration.dispatch(k).seconds=1;
end
save(c.snapshotFile,'record','-v7'); nf_resources('ConfigDir',folder);
r=nf_compute('plan','mtimes',a,b); assert(strcmp(r.id,id),r.reason);
[out,r]=nf_compute('mtimes',a,b); assert(strcmp(r.id,id),r.reason);
assert(max(abs(out(:)-reference(:)))<=16*eps('single')*32*32);
for mode={'standard','robust'}
    [~,guard]=hnf_arithmetic_scope({'arithmetic',mode{1}});
    [out,r]=nf_compute('mtimes',a,b); assert(strcmp(r.id,id) && all(isfinite(out(:))));
    scientific=hnf_arithmetic_compute('mtimes',a,b);
    assert(isequal(scientific,out));
    clear guard
end
t=a; t(1)=NaN; [out,r]=nf_compute('mtimes',t,b);
assert(strcmp(r.id,'cpu') && isequaln(out,t*b));
guard=nf_compute('cpuScope'); [out,r]=nf_compute('mtimes',a,b);
assert(strcmp(r.id,'cpu') && isequal(out,reference)); clear guard
[out,r]=nf_compute('permute',a,[2 1]); assert(strcmp(r.id,'cpu') && isequal(out,a.'));
[~,r]=nf_compute('mtimes',a(1:2,:),b(:,1:2)); assert(strcmp(r.id,'cpu'));
record.inventory.providers(hit).library='different BLAS'; save(c.snapshotFile,'record','-v7');
nf_resources('ConfigDir',folder); [~,r]=nf_compute('mtimes',a,b); assert(strcmp(r.id,'cpu'));
record.inventory=original.inventory; record.calibration.gatewayKey='different build'; save(c.snapshotFile,'record','-v7');
nf_resources('ConfigDir',folder); [~,r]=nf_compute('mtimes',a,b); assert(strcmp(r.id,'cpu'));
record.calibration.gatewayKey=original.calibration.gatewayKey;
for k=1:numel(record.calibration.dispatch), record.calibration.dispatch(k).cpuSeconds=.1; end
save(c.snapshotFile,'record','-v7'); edit_setting(c,sprintf('policy.preferredDevice=''%s'';',id));
nf_resources('ConfigDir',folder); [~,r]=nf_compute('mtimes',a,b); assert(strcmp(r.id,'cpu'));
record=original; record.calibration.schemaVersion=1; save(c.snapshotFile,'record','-v7');
nf_resources('ConfigDir',folder); [~,r]=nf_compute('mtimes',a,b); assert(strcmp(r.id,'cpu'));
edit_setting(c,'policy.useAccelerators=false;');
cfg=nf_resources('recalibrate','ConfigDir',folder);
assert(isempty(cfg.calibration.dispatch) && ~cfg.policy.useAccelerators);
fprintf('PASS %s, real synchronous numerical dispatch and calibrated CPU/identity fallbacks.\n',id);
end

function value=wrong_precision(~,~,a,b,varargin)
% Simulate a provider that silently quantizes the inputs before multiplication.
value=cast(round(double(a)*16)/16*double(b),class(a));
end

function value=drop_long_product(~,~,a,b,varargin)
% Deliberately lose the site fixture result while passing the layout sentinel.
if size(a,2)>10000, value=zeros(size(a,1),size(b,2),class(a)); else, value=a*b; end
end

function edit_setting(c,command)
% Append one command to an isolated test profile and preserve its other settings.
f=fopen(c.settingsFile,'at'); assert(f>=0);
fprintf(f,'\n%s\n',command); fclose(f);
end
