function folder = nf_deploy_sandbox_dir(root,create)
% Resolve the per-user working directory without creating it for path checks.
%
% Use the optional creation flag when the caller needs a writable sandbox. A path-only
% query also supports checking whether a run is properly isolated.
if nargin<2, create=false; end
requested=getenv('NF_SANDBOX_HOME');
if isempty(requested), requested=fullfile(prefdir,'NeuroFreq','sandbox'); end
if isempty(regexp(requested,'^(?:/|[A-Za-z]:[/\\]|\\\\)','once'))
    error('NeuroFreq:SandboxPath','NF_SANDBOX_HOME requires an absolute directory.');
end
root=nf_canonical(root); folder=nf_canonical(requested);
% An ancestor of the distribution would also expose its release files.
if nf_under(root,folder) || (nf_under(folder,root) && ~nf_under(folder,fullfile(root,'sandbox')))
    error('NeuroFreq:SandboxPath','Choose the dedicated sandbox subtree or a user-owned directory outside NF.');
end
if create && ~isfolder(folder)
    [ok,msg]=mkdir(folder);
    if ~ok, error('NeuroFreq:SandboxStorage','Cannot create %s. %s',folder,msg); end
end
end
