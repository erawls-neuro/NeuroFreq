function [x,scale] = hnf_stats_scale(x,varargin)
% Scale finite columns across observations with a positive power of two.
% Standard mode defaults to unit scaling. An explicit common scale can be
% reused on other observations.
% Equilibrate measurement columns with exact powers of two. Common positive
% scaling preserves correlations, t statistics, and the sign/permutation null.
[varargin, arithmeticGuard, useRobust] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
if numel(varargin)>1, error('NeuroFreq:Scale','Expected at most one supplied scale.'); end
if isempty(varargin) && ~useRobust
    dims = size(x); dims(1) = 1;
    scale = ones(dims);
    return
end
if isempty(varargin)
    magnitude = max(abs(x),[],1);
    [~,exponent] = log2(magnitude);
    scale = pow2(exponent - 1);
    scale(magnitude == 0) = 1;
else
    scale = varargin{1};
end
x = x ./ scale;
end
