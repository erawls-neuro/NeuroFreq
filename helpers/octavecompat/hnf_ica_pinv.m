function inverse = hnf_ica_pinv(matrix, varargin)
% Return the inverse mixing estimate for ICA reconstruction. For ordinary
% dense numeric input, match the cutoff convention of the current
% interpreter when using the scaled pseudoinverse.
% Retain the host pinv cutoff for reconstruction of an ICA mixing matrix.
% Full CPU single/double matrices use the scaled Moore-Penrose solver. The
% original host function owns dispatch for sparse/GPU/toolbox classes.
% Append 'arithmetic','standard' to use conventional arithmetic in this call and its helpers.

[~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
if ~hnf_arithmetic_enabled() || ~isfloat(matrix) || issparse(matrix) || isa(matrix,'gpuArray') || ...
        isa(matrix,'distributed') || isa(matrix,'tall')
    inverse = pinv(matrix);
    return
end
if exist('OCTAVE_VERSION','builtin')
    opts = struct('relativeTolerance',max(size(matrix))*eps(class(matrix)));
else
    % MATLAB defines its absolute cutoff using spacing at the largest
    % singular value; eps(sigmaMax) is not generally sigmaMax * eps(1).
    sigma = norm(matrix);
    if isinf(sigma) && all(isfinite(matrix(:)))
        % Represent the exponent separately when the 2-norm exceeds realmax.
        scale = max(abs(matrix(:)));
        [fraction,exponent] = log2(scale);
        [~,shift] = log2(fraction*norm(matrix./scale));
        spacing = pow2(eps(class(matrix)),exponent+shift-1);
    else
        spacing = eps(sigma);
    end
    opts = struct('absoluteTolerance',double(max(size(matrix)))*double(spacing));
end
inverse = hnf_robpinv(matrix,opts);
end
