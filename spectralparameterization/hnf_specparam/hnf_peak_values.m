function [values,basis,u] = hnf_peak_values(freqs, centers, heights, widths, shape, varargin)
% Evaluate Gaussian or Lorentzian peaks on compatible broadcast dimensions.
%
% centers and widths are in Hz. Return height-scaled peak values,
% unit-height basis and standardized displacement u. Gaussian widths are SD,
% Cauchy widths are half-width at half-height. Broadcast dimensions may
% cover several peaks per frequency grid.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,5,0); %#ok<NASGU>
end
distance = bsxfun(@minus,freqs,centers);
u = bsxfun(@rdivide,distance,widths);
if strcmp(shape,'cauchy')
    basis = 1./(1+u.^2);
    values = bsxfun(@times,heights,basis);
    % Squaring u can overflow while height/u² remains representable.
    if ~hnf_arithmetic_enabled(), return; end
    threshold = sqrt(realmax)/2;
    if isa(u,'single'), threshold = sqrt(realmax('single'))/2; end
    tail = abs(u) > threshold;
    if any(tail(:))
        inverse = bsxfun(@rdivide,widths,distance);
        inverse(~tail) = 0;
        fraction = inverse(tail).^2;
        basis(tail) = fraction./(1+fraction);
        % Heights can introduce additional output axes beyond those of u.
        weightedTail = (heights.*inverse).*inverse./(1+inverse.^2);
        mask = tail & true(size(values));
        values(mask) = weightedTail(mask);
    end
else
    e = -0.5.*u.*u;
    basis = exp(e);
    values = bsxfun(@times,heights,basis);
    % A very large height can offset underflow of the unweighted tail.
    if ~hnf_arithmetic_enabled(), return; end
    threshold = log(realmin);
    if isa(e,'single'), threshold = log(realmin('single')); end
    tail = bsxfun(@and,e < threshold,abs(heights)>1);
    if any(tail(:))
        weightedTail = sign(heights).*exp(log(abs(heights))+e);
        values(tail) = weightedTail(tail);
    end
end
end
