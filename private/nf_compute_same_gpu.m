function same=nf_compute_same_gpu(inventory,gpu)
% NF_COMPUTE_SAME_GPU  Reuse a score only for the same library, driver and device.
% Provider IDs are vendor-qualified. Two libraries on one physical GPU retain
% separate timings. Legacy CLI profiles have no vendor provider records.
same=false;
providers=nf_resource_value(inventory,'providers',struct([]));
if isempty(providers) || isempty(nf_resource_value(gpu,'library','')) || isempty(nf_resource_value(gpu,'driver','')), return; end
i=find(strcmp(gpu.id,{providers.id})); if numel(i)~=1, return; end
fields={'backend','library','driver','name','vendor','architecture','platform','uuid','pciBusId','idSource'};
for k=1:numel(fields)
    if ~isequal(nf_resource_value(providers(i),fields{k},''),nf_resource_value(gpu,fields{k},'')), return; end
end
same=true;
end
