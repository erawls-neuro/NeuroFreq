function same = nf_compute_same_gpu(inv,gpu)
% Match the actual device, driver and execution provider against the profile.
same = false; previous = nf_resource_value(inv,'gpus',struct([]));
if strcmpi(nf_resource_value(gpu,'backend',''),'opencl') && (strncmp(gpu.id,'opencl-model-',13) || ...
        (isempty(nf_resource_value(gpu,'uuid','')) && isempty(nf_resource_value(gpu,'pciBusId',''))))
    return
end
if strcmpi(nf_resource_value(gpu,'backend',''),'metal') && (~strcmp(nf_resource_value(gpu,'idSource',''),'registry-id') || ...
        isempty(regexp(gpu.id,'^metal-registry-[0-9a-fA-F]+$','once'))), return; end
if isempty(previous), return; end
hit = find(strcmp({previous.id},gpu.id));
if numel(hit)~=1, return; end
previous = previous(hit);
keys = {'backend','name','platform','driver','architecture','vendor','uuid','pciBusId'};
for i=1:numel(keys)
    if ~isequal(nf_resource_value(previous,keys{i},''),nf_resource_value(gpu,keys{i},'')), return; end
end
same = true;
end
