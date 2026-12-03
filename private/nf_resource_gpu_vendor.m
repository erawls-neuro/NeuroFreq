function vendor=nf_resource_gpu_vendor(label)
% NF_RESOURCE_GPU_VENDOR  Normalize known hardware maker names across OS and library probes.
% Return an empty key for unrecognized labels. Two unknown makers cannot
% establish a match or prove a contradiction between observations.
v=lower(strtrim(label)); vendor='';
if ~isempty(strfind(v,'advanced micro devices')) || ~isempty(strfind(v,'ati technologies')), v='amd'; end
for known={'nvidia','intel','apple','amd'}
    if ~isempty(strfind(v,known{1})), vendor=known{1}; return; end
end
end
