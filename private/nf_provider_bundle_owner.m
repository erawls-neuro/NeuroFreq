function [owner,key]=nf_provider_bundle_owner(location)
% Recognize distributions that ship complete copies of other toolboxes.
% Walk ancestors so an off-path package found in a user folder and a user
% who used genpath on HAPPE both get the same ownership decision.
%
% Return the enclosing bundle's path and catalog key for a discovered entry point so
% bundled copies can be handled separately.
owner=''; key='';
if isempty(location), return; end
base=nf_canonical(location);
while true
    if isfile(fullfile(base,'scripts','pipeline_steps','happe_detectBadChans.m'))
        owner=base; key='happe'; return
    end
    if isfile(fullfile(base,'adjusted_adjust_scripts','adjusted_ADJUST.m'))
        owner=base; key='made'; return
    end
    parent=fileparts(base);
    if isempty(parent) || strcmp(base,parent), break; end
    base=parent;
end
end
