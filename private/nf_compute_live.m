function [host,providers]=nf_compute_live(session,gateway,policy)
% NF_COMPUTE_LIVE  Refresh allocation and memory evidence for a vendor call.
% Reuse board identity from the active session, never a cached free-memory
% measurement. A device with missing runtime telemetry can request a full
% management probe if OS telemetry could previously qualify its provider.
[host.cpu,host.memory,host.host]=nf_resource_host([],session);
physical=nf_resource_value(session,'gpus',struct([]));
for k=1:numel(physical)
    physical(k).freeBytes=NaN; physical(k).recommendedAvailableBytes=NaN;
end
raw=gateway('probe');
[~,providers]=nf_resource_gpu_inventory(raw,physical,false,policy.disabledDevices);
for k=1:numel(providers)
    g=providers(k);
    if isfinite(g.freeBytes) || isfinite(g.recommendedAvailableBytes), continue; end
    previous=nf_resource_value(session,'providers',struct([]));
    if isempty(previous), continue; end
    match=find(strcmp(g.id,{previous.id}));
    if numel(match)==1 && isfinite(previous(match).freeBytes)
        [~,~,~,~,~,~,providers]=nf_resource_gpus('probe',policy);
        return
    end
end
end
