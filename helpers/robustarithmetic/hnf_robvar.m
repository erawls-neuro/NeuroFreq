function [v, info] = hnf_robvar(x, varargin)
% HNF_ROBVAR  Variance or squared robust scale with explicit overflow policy.
%   'arithmetic','standard' (top-level default) calls native VAR on the selected or winsorized observations
%   and uses squared MAD when that estimator is requested.
%   V = HNF_ROBVAR(X,DIM,OPTS) accepts HNF_ROBSTD options (same defaults).
%   method='std' is classical variance (complex uses absolute squares).
%   method='mad' gives squared normal-consistent MAD, not sample variance.
%   method='winsor' gives variance after quantile clipping. An SD can be
%   representable even when its square cannot: opts.overflow controls this.
[positional,argumentCount,scope,enabled] = hnf_arithmetic_arguments(varargin,1,2); %#ok<ASGLU>
dim = positional{1};
opts = positional{2};
if argumentCount < 2, dim = []; end
if argumentCount < 3, opts = struct; end
if ~enabled && ~isfield(opts,'overflow'), opts.overflow='allow'; end
opts = stat_options(opts,struct('method','std','normalization',0, ...
    'consistency',1.482602218505602,'trim',.1,'nonfinite','error','overflow','error'));
if ~enabled && any(strcmp(opts.method,{'std','winsor'}))
    stat_number(opts.normalization,0,1,'normalization',true);
    stat_number(opts.consistency,0,Inf,'consistency'); stat_number(opts.trim,0,.5-eps,'trim');
    [~,keep,n,~,~,shape,order,bad,raw]=stat_prepare(x,dim,opts.nonfinite,strcmp(opts.method,'std'));
    if strcmp(opts.method,'winsor')
        raw=stat_transform(raw,keep,'winsor',opts.trim);
    else
        raw(~keep)=NaN;
    end
    v=var(raw,opts.normalization,1,'omitnan');
    if strcmp(opts.nonfinite,'propagate'), v(bad)=NaN; end
    [v,overflow]=stat_overflow(v,opts.overflow);
    v=stat_restore(v,shape,order);
    if nargout>1
        info=struct('method',opts.method,'nonfinite',opts.nonfinite, ...
            'count',stat_restore(n,shape,order),'normalization',opts.normalization, ...
            'constant',v==0,'overflow',stat_restore(overflow,shape,order), ...
            'invalid',stat_restore(bad,shape,order),'quantity','variance');
        if strcmp(opts.method,'winsor'), info.quantity='squared scale'; end
    end
    return
end
if nargout > 1, [s,info] = hnf_robstd(x,dim,opts);
else, s = hnf_robstd(x,dim,opts); end
[v,overflow] = stat_overflow(s.*s,opts.overflow);
if nargout > 1
    info.overflow = info.overflow | overflow;
    info.quantity = 'squared scale';
    if strcmp(opts.method,'std'), info.quantity = 'variance'; end
end
end
