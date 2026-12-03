function y = stat_restore(a, shape, order)
% Restore the original axis order after processing reduction slices as
% columns. The replacement axis length comes from the result, permitting
% multiple quantiles as well as scalar reductions.
shape(order(1)) = size(a,1);
y = hnf_arithmetic_compute('ipermute',reshape(a,shape(order)),order);
end
