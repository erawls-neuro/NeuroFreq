function test_tensor_routing()
% TEST_TENSOR_ROUTING  Exercise the built MEX, local calibration and public routing.
% run.sh supplies an isolated mock driver, a cuTENSOR v2 ABI fixture, and a
% new temp profile. Replacing the ranking margin below makes selection
% deterministic. These host-side timings give no physical speed estimate.
root=getenv('NF_TENSOR_ROOT'); folder=getenv('NF_TENSOR_PROFILE');
assert(~isempty(folder) && ~isfolder(folder),'Expected a disposable profile.');
addpath(root); cfg=nf_resources('ConfigDir',folder);
ep=cfg.liveInventory.providers;
ix=find(strcmp({ep.backend},'cutensor')); assert(numel(ix)==1,cfg.vendorGatewayStatus);
id=ep(ix).id; data=load(cfg.snapshotFile,'record'); record=data.record;
rows=record.calibration.dispatch;
hit=find(strcmp({rows.id},id) & strcmp({rows.operation},'permute') & [rows.correct]);
assert(numel(hit)>=4,'Expected byte-exact passing single and double calibration cases.');
for i=hit, rows(i).seconds=.01; rows(i).cpuSeconds=2; end
record.calibration.dispatch=rows; save(cfg.snapshotFile,'record','-v7');
nf_resources('ConfigDir',folder);
for t={'single','double'}
    a=reshape(cast(mod(1:(32*512*32),8191)-4095,t{1}),[32 512 32]); order=[2 1 3];
    [v,route]=nf_compute('permute',a,order); assert(strcmp(route.id,id),route.reason);
    reference=permute(a,order); assert(isequal(typecast(v(:),'uint8'),typecast(reference(:),'uint8')));
    a(1)=-cast(0,t{1}); plan=nf_compute('plan','permute',a,order); assert(strcmp(plan.id,'cpu'));
    [v,route]=nf_compute('permute',a,order); assert(strcmp(route.id,'cpu'));
    reference=permute(a,order); assert(isequal(typecast(v(:),'uint8'),typecast(reference(:),'uint8')));
    guard=nf_compute('cpuScope'); a(1)=1;
    [~,route]=nf_compute('permute',a,order); assert(strcmp(route.id,'cpu')); clear guard
end
fprintf('PASS cuTENSOR through the production MEX, calibration, public selection and exact CPU fallback (simulated driver).\n');
end
