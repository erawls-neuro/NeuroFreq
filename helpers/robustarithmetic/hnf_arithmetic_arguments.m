function [args,argumentCount,scope,enabled,tail] = hnf_arithmetic_arguments(args,required,optional)
% Strip the trailing mode pair before resolving a helper's positional API.
% The caller holds scope for its entire call, including nested reductions.
% Request TAIL to retain options following the legacy positional slots.
[args,scope,enabled] = hnf_arithmetic_scope(args);
n = numel(args);
if nargout >= 5
    tail = args(optional+1:end);
    n = min(n,optional);
    args = args(1:n);
elseif n > optional
    error('NeuroFreq:ArithmeticArguments','Too many positional inputs.');
end
argumentCount = required+n;
if n < optional, args(n+1:optional) = {[]}; end
end
