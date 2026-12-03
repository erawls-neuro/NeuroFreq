function [inventory, slurmText, gresText, details] = nf_resource_inventory(policy)
% NF_RESOURCE_INVENTORY  Inspect the current node without calibration.
%   r = nf_resource_inventory();
%   [r,node,devices,detail] = nf_resource_inventory(config.policy);
% The optional text outputs are ready for review by a Slurm administrator.
% detail.ready indicates suitability for whole-node export. Measurements
% taken inside a restricted allocation do not describe a complete node.
%
% inventory.gpus describes physical hardware for node/GRES export. A card can
% have several eligible math libraries, recorded separately in inventory.providers.
% Each provider ID identifies an execution route and has its own calibration.
% The CPU and GPU records describe the current process environment. Request additional
% outputs for candidate slurm.conf and gres.conf fragments and the diagnostics that
% accompany them.
if nargin < 1
    folder = nf_resource_location('');
    policy = nf_resource_defaults(fullfile(folder,'native-cache'));
end
[cpu,memory,host] = nf_resource_host();
[gpus,~,notes,complete,gatewayKey,restricted,providers] = nf_resource_gpus('probe',policy);
if restricted
    % Jobs managed outside Slurm and device-only masks can leave the entire
    % CPU visible. Their GRES view still cannot describe the physical node.
    host.inventoryComplete = false;
    host.restrictionReasons{end+1} = 'restricted GPU visibility';
    host.scope = strjoin(host.restrictionReasons,', ');
end
host.slurmdOutput = '';
if ~ispc && host.inventoryComplete && ~host.inAllocation
    [status,output] = nf_resource_command({'slurmd','-C'},5,65536);
    if status == 0, host.slurmdOutput = output; end
end
inventory = struct('schemaVersion',2,'capturedAt',datestr(now,30), ...
    'host',host,'cpu',cpu,'memory',memory,'gpus',{gpus}, ...
    'providers',{providers},'gpuInventoryComplete',logical(complete),'gatewayKey',gatewayKey,'notes',{notes});
if nargout > 1
    [slurmText,gresText,details] = nf_resource_slurm(inventory);
end
end
