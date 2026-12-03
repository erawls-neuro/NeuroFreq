function result = hnf_mex_available(name,policy)
% HNF_MEX_AVAILABLE    Test whether a native NF kernel can be dispatched.
% A kernel name returns logical availability on the active interpreter path.
% An initialized build scope admits only the exact binaries chosen on entry.
% A second argument with the client's absolute kernel path adds a worker
% constraint for parfor. An empty client path disables the worker kernel.
% previous = hnf_mex_available('scope',policy) replaces the active policy
% and returns the old value for the caller's cleanup guard. Use [] to restore
% ordinary interpreter resolution. This query never compiles a binary.
persistent active
if nargin==2 && strcmp(name,'scope')
    result = active;
    active = policy;
    return
end
if isstruct(active)
    result = isfield(active,name) && strcmp(which(name),active.(name));
else
    result = exist(name,'file')==3;
end
if result && nargin==2
    result = ~isempty(policy) && strcmp(which(name),policy);
end
end
