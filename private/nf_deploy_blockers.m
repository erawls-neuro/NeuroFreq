function files=nf_deploy_blockers(r)
% A changed executable in an active NF source directory could be reached
% indirectly by an otherwise pristine analysis. Missing/modified release data
% used by analyses matter too. Edits in documentation and tests are reported
% without disabling scientific calls.
%
% Return a stable list of changed release paths whose presence or absence can affect
% runtime dispatch.
paths=[r.missing(:); r.modified(:); r.added(:); r.unsafe(:)];
files={};
for k=1:numel(paths)
    f=strrep(paths{k},'\','/');
    [~,blocking]=nf_deploy_entry(f);
    if blocking || any(strcmp(f,r.unsafe))
        files{end+1,1}=f; %#ok<AGROW>
    end
end
files=unique(files,'stable');
end
