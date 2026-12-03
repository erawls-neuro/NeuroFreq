function [providers,existing,expected]=nf_runtime_config(root)
% NF_RUNTIME_CONFIG  Read the installation's selected providers once per caller.
% NF_INIT and NF_RUN use this schema for the same checkout and interpreter.
% An unconfigured source checkout returns an empty struct and blank existing
% path. The expected path remains useful for diagnostics and future installs.
expected=nf_runtime_file(root);
existing=''; providers=struct();
if ~isfile(expected), return; end
data=load(expected,'config');
if ~isfield(data,'config') || ~isstruct(data.config) || ~isscalar(data.config) || ...
        ~all(isfield(data.config,{'scopePaths','eeglabRoot'}))
    error('NeuroFreq:InvalidConfiguration','Run nf_install to rebuild %s.',expected);
end
existing=expected; providers=data.config;
end
