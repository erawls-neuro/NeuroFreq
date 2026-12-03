function test_nf_resource_fit()
% Matrix-only sizing uses metadata, even for dimensions too large to allocate.
%
% Compare declared peak bytes, largest allocation and live budget, including overflow
% before any matrix is allocated.
cfg.policy = struct('memoryFraction',0.8,'disabledDevices',{{}});
g = struct('id','device-a','backend','opencl','driver','old','memoryDomain','device', ...
    'totalBytes',10000,'freeBytes',5000,'maxAllocationBytes',3000);
inv = struct('memory',struct('totalBytes',5000,'availableBytes',1250),'gpus',g);
cfg.inventory=inv;
f = @(id,d,ty,varargin) nf_resource_fit(cfg,id,d,ty,'LiveInventory',inv,varargin{:});
r=f('cpu',[2;3;4;5;6],'int16','Complex',true,'Copies',2,'WorkspaceBytes',10);
assert(r.matrixBytes==2880 && r.peakBytes==5770 && r.largestAllocationBytes==2880 && strcmp(r.status,'too-large'));
classes={'double','single','int64','uint64','int32','uint32','int16','uint16','int8','uint8','logical'};
width=[8 4 8 8 4 4 2 2 1 1 1];
for i=1:numel(classes)
    r=f('cpu',[2 3],classes{i}); assert(r.matrixBytes==6*width(i) && strcmp(r.status,'fits'));
end
r=f('cpu',[10 100],'uint8'); assert(r.budgetBytes==1000 && strcmp(r.status,'fits') && strcmp(r.source,'supplied snapshot'));
r=f('cpu',1001,'uint8'); assert(strcmp(r.status,'too-large'));
r=f(g.id,800,'single'); assert(r.peakBytes==3200 && strcmp(r.status,'too-large')); % Single allocation cap
r=f(g.id,500,'single','Copies',2); assert(r.peakBytes==4000 && r.largestAllocationBytes==2000 && strcmp(r.status,'fits'));
r=f(g.id,100,'uint8','WorkspaceBytes',3100); assert(strcmp(r.status,'too-large'));
r=f(g.id,100,'uint8','WorkspaceBytes',3100,'LargestWorkspaceBytes',1550); assert(strcmp(r.status,'fits'));
r=f('missing',1,'single'); assert(strcmp(r.status,'not-visible'));
z=inv; z.gpus=struct([]); r=nf_resource_fit(cfg,g.id,2,'single','LiveInventory',z); assert(strcmp(r.status,'not-visible'));
z.gpus=[g g]; r=nf_resource_fit(cfg,g.id,2,'single','LiveInventory',z); assert(strcmp(r.status,'not-visible'));
z=inv; z.gpus.freeBytes=NaN; r=nf_resource_fit(cfg,g.id,1,'uint8','LiveInventory',z); assert(strcmp(r.status,'unknown'));
r=nf_resource_fit(cfg,g.id,501,'double','LiveInventory',z); assert(strcmp(r.status,'too-large'));
z.gpus.totalBytes=100; r=nf_resource_fit(cfg,g.id,81,'uint8','LiveInventory',z); assert(strcmp(r.status,'too-large'));
z=inv; z.gpus.maxAllocationBytes=NaN; r=nf_resource_fit(cfg,g.id,1,'uint8','LiveInventory',z); assert(strcmp(r.status,'unknown'));
z.gpus.backend='management'; r=nf_resource_fit(cfg,g.id,1,'uint8','LiveInventory',z); assert(strcmp(r.status,'fits'));
% A current report may be used for a capacity query after a driver upgrade.
z=inv; z.gpus.driver='new'; z.gpus.freeBytes=100; r=nf_resource_fit(cfg,g.id,81,'uint8','LiveInventory',z);
assert(strcmp(r.status,'too-large'));
z=inv; z.memory.availableBytes=0; r=nf_resource_fit(cfg,'cpu',[3 0 9],'double','Copies',3,'LiveInventory',z);
assert(r.matrixBytes==0 && r.peakBytes==0 && strcmp(r.status,'fits'));
r=nf_resource_fit(cfg,'cpu',[3 0 9],'double','WorkspaceBytes',1,'LiveInventory',z); assert(strcmp(r.status,'too-large'));
% UMA single pool is bounded by both available reports; they are never added.
z=inv; z.gpus.memoryDomain='shared'; z.memory.availableBytes=300; z.gpus.freeBytes=400;
r=nf_resource_fit(cfg,g.id,241,'uint8','LiveInventory',z); assert(strcmp(r.status,'too-large'));
r=nf_resource_fit(cfg,g.id,240,'uint8','LiveInventory',z); assert(strcmp(r.status,'fits'));
z.gpus.freeBytes=NaN; r=nf_resource_fit(cfg,g.id,100,'uint8','LiveInventory',z); assert(strcmp(r.status,'unknown'));
% Metal's working-set estimate qualifies a fit without inventing free VRAM.
z=inv; z.gpus.backend='metal'; z.gpus.freeBytes=NaN; z.gpus.recommendedAvailableBytes=2000;
r=nf_resource_fit(cfg,g.id,1600,'uint8','LiveInventory',z);
assert(strcmp(r.status,'fits') && isnan(r.availableBytes) && r.recommendedAvailableBytes==2000 && r.deviceBudgetBytes==1600);
r=nf_resource_fit(cfg,g.id,1601,'uint8','LiveInventory',z); assert(strcmp(r.status,'too-large'));
z.gpus.freeBytes=500; r=nf_resource_fit(cfg,g.id,401,'uint8','LiveInventory',z);
assert(strcmp(r.status,'too-large') && r.availableBytes==500 && r.budgetBytes==400);
z.gpus.freeBytes=NaN; z.gpus.memoryDomain='unknown'; % treat unclassified memory as shared
r=nf_resource_fit(cfg,g.id,1001,'uint8','LiveInventory',z);
assert(strcmp(r.status,'too-large') && r.budgetBytes==1000 && r.hostBudgetBytes==1000);
z.memory.availableBytes=NaN; r=nf_resource_fit(cfg,g.id,50,'uint8','LiveInventory',z);
assert(strcmp(r.status,'unknown') && isnan(r.budgetBytes));
r=nf_resource_fit(cfg,g.id,1601,'uint8','LiveInventory',z); assert(strcmp(r.status,'too-large'));
z.gpus.memoryDomain='device'; z.gpus.maxAllocationBytes=NaN;
r=nf_resource_fit(cfg,g.id,10,'uint8','LiveInventory',z); assert(strcmp(r.status,'unknown'));
z.gpus.maxAllocationBytes=5;
r=nf_resource_fit(cfg,g.id,6,'uint8','LiveInventory',z); assert(strcmp(r.status,'too-large'));
z.gpus.backend='opencl'; r=nf_resource_fit(cfg,g.id,1,'uint8','LiveInventory',z);
assert(strcmp(r.status,'unknown')); % OpenCL has no Metal allowance.
cfg.policy.useAccelerators=false;
r=nf_resource_fit(cfg,g.id,1,'uint8','LiveInventory',inv); assert(strcmp(r.status,'disabled'));
r=nf_resource_fit(cfg,'cpu',1,'uint8','LiveInventory',inv); assert(strcmp(r.status,'fits'));
cfg.policy.useAccelerators=true; z.gpus.uuid='device-uuid'; cfg.policy.disabledDevices={'DEVICE-UUID'};
r=nf_resource_fit(cfg,g.id,1,'uint8','LiveInventory',z); assert(strcmp(r.status,'disabled'));
cfg.policy.disabledDevices={g.id}; r=nf_resource_fit(cfg,g.id,1,'uint8','LiveInventory',inv); assert(strcmp(r.status,'disabled'));
% A physical device and its two BLAS providers have independent memory ceilings.
z=inv; z.gpus.id='physical-board'; route=g;route.physicalId=z.gpus.id;route.backend='mps';
route.id='mps-registry-board';route.freeBytes=NaN;route.recommendedAvailableBytes=2000;
z.providers=route; cfg.policy.disabledDevices={};
r=nf_resource_fit(cfg,route.id,100,'uint8','LiveInventory',z); assert(strcmp(r.status,'fits') && isnan(r.availableBytes));
cfg.policy.disabledDevices={route.physicalId};
r=nf_resource_fit(cfg,route.id,100,'uint8','LiveInventory',z); assert(strcmp(r.status,'disabled'));
invalid(@() f('cpu',[-1 1],'single'));
invalid(@() f('cpu',[1.5 2],'single'));
invalid(@() f('cpu',NaN,'single'));
invalid(@() f('cpu',1,'other'));
invalid(@() f('cpu',1,'single','Copies',0));
invalid(@() f('cpu',1,'single','WorkspaceBytes',1,'LargestWorkspaceBytes',0));
invalid(@() f('cpu',1,'single','WorkspaceBytes',1,'LargestWorkspaceBytes',2));
invalid(@() f('cpu',flintmax,'uint8','WorkspaceBytes',1));
invalid(@() f('cpu',[3 3002399751580331],'uint8')); % True product is flintmax+1.
end

function invalid(fn)
% Require rejection of a malformed or unrepresentable memory request.
raised=false;
try, fn(); catch, raised=true; end
assert(raised);
end
