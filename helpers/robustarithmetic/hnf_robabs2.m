function [y, info] = hnf_robabs2(x, varargin)
% HNF_ROBABS2  Explicitly named alias for HNF_ROBPOWER (magnitude squared).
%   Select 'arithmetic','robust' (default) or 'arithmetic','standard'.
%   Both modes delegate to hnf_robpower, including the caller's selected
%   output units and range policy.
% See HNF_ROBPOWER for options, including log-power output without overflow.
[positional,argumentCount,scope,enabled] = hnf_arithmetic_arguments(varargin,1,1); %#ok<ASGLU>
opts = positional{1};
if argumentCount < 2, opts = []; end
if nargout > 1
    [y,info] = hnf_robpower(x,opts);
else
    y = hnf_robpower(x,opts);
end
end
