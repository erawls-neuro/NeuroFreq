function inventory = nf_resource_inventory(policy)
% NF_RESOURCE_INVENTORY  Inspect resources available to this local NF process.
%   r = nf_resource_inventory();
%   r = nf_resource_inventory(config.policy);
% inventory.gpus describes distinct physical hardware. A card can expose
% several callable math libraries, recorded separately in inventory.providers.
% Each provider has independent timing evidence. CPU affinity, process memory
% limits and device visibility constrain the local resources available now.
if nargin < 1
    folder = nf_resource_location('');
    policy = nf_resource_defaults(fullfile(folder,'native-cache'));
end
[cpu,memory,host] = nf_resource_host();
[gpus,~,notes,complete,gatewayKey,restricted,providers] = nf_resource_gpus('probe',policy);
if restricted
    % Device masks can restrict GPU visibility while leaving the CPU visible.
    host.inventoryComplete = false;
    host.restrictionReasons{end+1} = 'restricted GPU visibility';
    host.scope = strjoin(host.restrictionReasons,', ');
end
inventory = struct('schemaVersion',2,'capturedAt',datestr(now,30), ...
    'host',host,'cpu',cpu,'memory',memory,'gpus',{gpus}, ...
    'providers',{providers},'gpuInventoryComplete',logical(complete),'gatewayKey',gatewayKey,'notes',{notes});
end
