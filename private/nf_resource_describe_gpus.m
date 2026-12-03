function devices=nf_resource_describe_gpus(devices,managed)
% Fill descriptive fields for a one-to-one vendor/model match. A model name
% never establishes device identity, driver compatibility, or free capacity.
%
% Keep descriptive evidence separate from executable backend capability and physical
% device identifiers.
if isempty(devices) || isempty(managed), return, end
runtimeKeys=arrayfun(@model_key,devices,'UniformOutput',false);
osKeys=arrayfun(@model_key,managed,'UniformOutput',false);
for i=1:numel(managed)
    os=managed(i); key=osKeys{i}; if isempty(key), continue, end
    matches=find(strcmp(runtimeKeys,key));
    if numel(matches)~=1 || sum(strcmp(osKeys,key))~=1, continue, end
    k=matches(1); d=devices(k);
    % Comparable hardware identifiers will be handled by the identity join.
    % In particular a disagreement cannot be repaired through a model label.
    if (~isempty(d.pciBusId) && ~isempty(os.pciBusId)) || (~isempty(d.uuid) && ~isempty(os.uuid)), continue, end
    fields={'architecture','appleGPUCores','managementDriver','processorName','memoryDomain'};
    changed=false;
    for j=1:numel(fields)
        f=fields{j}; a=d.(f); b=os.(f);
        % A model label can tighten a shared-memory allowance. A device-only
        % memory classification requires hardware identity, as it could
        % otherwise reduce the host memory reserved for a computation.
        if strcmp(f,'memoryDomain') && ~strcmp(b,'shared'), continue; end
        if ischar(a) && (isempty(a) || strcmp(a,'unknown')) && ~isempty(b) && ~strcmp(b,'unknown')
            d.(f)=b; changed=true;
        elseif isnumeric(a) && isnan(a) && isfinite(b)
            d.(f)=b; changed=true;
        end
    end
    if changed
        d.descriptionSource=['Unique vendor/model match to ' os.platform];
        devices(k)=d;
    end
end
end

function k=model_key(d)
% Normalize vendor and model spelling for descriptive matching. Return an empty key
% when either identity component is unavailable.
m=lower(strtrim(d.name)); vendor=nf_resource_gpu_vendor(d.vendor); k='';
if isempty(m) || isempty(vendor), return, end
m=regexprep(m,'\((?:r|tm)\)',''); m=regexprep(m,'\s+',' ');
k=[vendor '|' strtrim(m)];
end
