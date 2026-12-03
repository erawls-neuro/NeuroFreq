function [scale, root, nanSlice, infSlice] = elem_normparts(x,dim)
% Compute a per-slice component scale and the Euclidean length in scaled
% units. Return separate masks for NaN and infinity so the caller can
% implement its documented precedence.
scale = max(max(abs(real(x)),abs(imag(x))),[],dim);
safe = scale; safe(safe == 0 | ~isfinite(safe)) = 1;
z = x./safe;
root = sqrt(sum(real(z).^2 + imag(z).^2,dim,'double'));
nanSlice = any(isnan(x),dim); infSlice = any(isinf(x),dim);
end
