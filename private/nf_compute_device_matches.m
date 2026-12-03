function yes=nf_compute_device_matches(g,ids)
% NF_COMPUTE_DEVICE_MATCHES  Match explicit provider or physical device aliases.
% The same GPU can have both a vendor-native and a CLBlast provider. A stable
% UUID, PCI address or physical inventory ID applies to either of its routes.
aliases={g.id,nf_resource_value(g,'physicalId',''),nf_resource_value(g,'uuid',''), ...
    nf_resource_value(g,'rocrUuid',''),nf_resource_value(g,'pciBusId','')};
aliases=aliases(~cellfun(@isempty,aliases));
if ischar(ids), ids={ids}; end
if isempty(ids), yes=false; return; end
aliases=cellfun(@canonical,aliases,'UniformOutput',false);
ids=cellfun(@canonical,ids,'UniformOutput',false);
yes=any(ismember(aliases,ids));
end

function key=canonical(raw)
% Normalize hardware aliases without converting a library-qualified route
% into a physical UUID. A preference for one provider remains provider-only.
key=lower(strtrim(raw));
u=regexprep(key,'^(uuid-|gpu-)','');
if ~isempty(regexp(u,'^([0-9a-f]{32}|[0-9a-f]{8}(-[0-9a-f]{4}){3}-[0-9a-f]{12})$','once'))
    key=['uuid-' strrep(u,'-','')]; return
end
b=regexp(key,'^(?:pci-)?(?:0000)?([0-9a-f]{4}:[0-9a-f]{2}:[0-9a-f]{2}\.[0-7])$','tokens','once');
if ~isempty(b), key=['pci-' b{1}]; end
end
