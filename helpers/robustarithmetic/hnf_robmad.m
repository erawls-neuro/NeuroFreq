function [s, info] = hnf_robmad(x, varargin)
% HNF_ROBMAD  Median absolute deviation, raw by default (no toolbox needed).
%   'arithmetic','standard' (top-level default) takes the median of absolute deviations in original units.
%   S = HNF_ROBMAD(X,DIM,OPTS); real dense single/double; DIM=[] automatic.
%   opts.consistency=1 (raw MAD); choose 1.482602218505602 for asymptotic
%   normal-model scale. opts.nonfinite='error'|'omit'|'propagate' and
%   opts.overflow='error'|'allow'|'saturate'. See HNF_ROBSTD for degenerate cases.
[positional,argumentCount,scope,enabled] = hnf_arithmetic_arguments(varargin,1,2); %#ok<ASGLU>
dim = positional{1};
opts = positional{2};
if argumentCount < 2, dim = []; end
if argumentCount < 3, opts = struct; end
if ~enabled && ~isfield(opts,'overflow'), opts.overflow='allow'; end
opts = stat_options(opts,struct('consistency',1,'nonfinite','error','overflow','error'));
opts.method = 'mad';
if nargout > 1, [s,info] = hnf_robstd(x,dim,opts);
else, s = hnf_robstd(x,dim,opts); end
end
