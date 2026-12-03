function [Xi,Yi,Zi] = nf_viewer_scalp(x,y,values,xi,yi,angular,varargin)
% Duplicate sensor coordinates provide one interpolation site. For phase,
% interpolate unit phasors so neighbouring +/-pi values meet near pi.
%
% Return interpolation coordinates and values on meshgrid(xi,yi). Fewer than three
% non-collinear unique sites yield a NaN grid. Angular values use radians.
[~,robust] = nf_viewer_options(varargin,0);
[sites,~,group] = unique([x(:),y(:)],'rows');
if angular, values = exp(1i*values); end
average = @(v) nf_viewer_pool(v,1,false,robust);
% Octave 11 accumarray requires the same result type at every site. A mean
% phasor can have zero imaginary part at one location and a nonzero part at
% another, so reduce the real coordinates of these phasors separately.
observed = accumarray(group,real(values(:)),[],average);
if angular
    observed = complex(observed,accumarray(group,imag(values(:)),[],average));
end
[Xi,Yi] = meshgrid(xi,yi);
if size(sites,1)<3 || rank([ones(size(sites,1),1) sites])<3
    Zi = nan(size(Xi));
    return
end
% Fit the biharmonic interpolation in scaled units so solving for its
% coefficients cannot overflow simply through the observed signal scale.
scale = 1;
if robust
    scale = max(max(abs(real(observed))),max(abs(imag(observed))));
    if scale==0, scale=1; end
    observed = observed ./ scale;
end
Zi = griddata(sites(:,1),sites(:,2),real(observed),Xi,Yi,'v4');
if angular
    Zi = Zi+1i*griddata(sites(:,1),sites(:,2),imag(observed),Xi,Yi,'v4');
    undefined = abs(Zi).*scale<8*eps;
    Zi = angle(Zi);
    Zi(undefined) = NaN;
else
    Zi = Zi.*scale;
end
end
