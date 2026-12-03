function nf_setpath(target)
% Apply the requested path, including its precedence, across package hooks.
%
% Apply the supplied path string as an ordered whole so package hooks cannot
% inadvertently retain a different provider preference.
if ~exist('OCTAVE_VERSION','builtin')
    path(target);
    return
end
% Octave always puts "." first. Calling path(target) reruns PKG_ADD for
% package roots. Statistics, for example, then promotes its own subfolders
% ahead of user directories, even if those directories were first on entry.
wanted = strsplit(target,pathsep);
wanted = wanted(~cellfun('isempty',wanted) & ~strcmp(wanted,'.'));
canonical = strjoin([{'.'},wanted],pathsep);
if strcmp(path,canonical), return; end
path(target);
if ~strcmp(path,canonical)
    % Moving existing entries with addpath does not rerun their package
    % initialization. Drop any additional paths introduced by the hooks.
    actual = strsplit(path,pathsep);
    extra = setdiff(actual,[{'.'},wanted],'stable');
    if ~isempty(extra), rmpath(extra{:}); end
    if ~isempty(wanted), addpath(wanted{:},'-begin'); end
end
end
