function [args, guard, enabled] = hnf_arithmetic_scope(args)
% HNF_ARITHMETIC_SCOPE  Resolve a routine's arithmetic keyword and scope it.
%   Keep GUARD alive for the call. Without an explicit option the routine
%   inherits its caller's mode. A top-level call defaults to 'standard'.
guard = [];
enabled = hnf_arithmetic_enabled();
if isempty(args), return, end
% Scan key positions backwards so 'method','robust' remains an estimator
% choice. Existing positional arguments may precede the name/value pairs.
found = [];
for k = numel(args)-1:-2:1
    key = args{k};
    if (ischar(key) && isrow(key) || isstring(key) && isscalar(key)) && strcmpi(key,'arithmetic')
        if ~isempty(found)
            error('NeuroFreq:ArithmeticOption','Specify arithmetic once per call.');
        end
        found = k;
    end
end
if isempty(found), return, end
value = args{found+1};
if ~((ischar(value) && isrow(value) || isstring(value) && isscalar(value)) && ...
        (strcmpi(value,'robust') || strcmpi(value,'standard')))
    error('NeuroFreq:ArithmeticOption','Use ''arithmetic'',''robust'' or ''arithmetic'',''standard''.');
end
args(found:found+1) = [];
selected = strcmpi(value,'robust');
if selected ~= enabled
    prior = enabled;
    % nf_run restores the search path independently. Capture the setter
    % handle while it resolves, including for root-only callers.
    setter = @hnf_arithmetic_enabled;
    guard = onCleanup(@() setter(prior));
    setter(selected);
    enabled = selected;
end
end
