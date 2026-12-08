function result = nf_viewer_pool(x,dim,angular,varargin)
% Average on the linear scale or on the unit circle. The normal path stays
% cheap for interactive redraws. Robust mode recomputes overflow or
% cancellation-prone slices with a compensated mean, preserving NaN omission.
[~,robust] = nf_viewer_options(varargin,0);
if angular, x = exp(1i*x); end
result = mean(x,dim,'omitnan');
if robust
    scale = max(max(abs(real(x)),[],dim),max(abs(imag(x)),[],dim));
    repair = scale>0 & isfinite(scale) & (~isfinite(result) | ...
        abs(result) <= sqrt(eps(class(result))).*scale);
    if any(repair(:))
        if ~isfloat(x), x = double(x); end
        if isempty(which('hnf_robmean'))
            % A direct viewer call or a callback can run after nf_run restores
            % the path. Scope the reducer and its private helpers to this call.
            stable = nf_run(@() hnf_robmean(x,dim,'omitnan','arithmetic','robust'));
        else
            stable = hnf_robmean(x,dim,'omitnan','arithmetic','robust');
        end
        result(repair) = stable(repair);
    end
end
if angular
    undefined = abs(result) < 8*eps(class(result));
    result = angle(result);
    result(undefined) = NaN;
end
end
