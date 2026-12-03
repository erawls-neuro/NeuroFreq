function mvl = hnf_mvl_vec(phas, pow, varargin)
% HNF_MVL_VEC    Fully vectorized Mean Vector Length (MVL) computation.
%
% MVL = | mean( pow .* exp(1i * phas), 1 ) |
%
% Computed over the FIRST dimension (samples), for arbitrary trailing dims.
%
% INPUTS
%   phas : phase array (radians), any size
%   pow  : amplitude/power array, same size as phas
%          First dimension is treated as the sample dimension.
%
% OUTPUT
%   mvl  : MVL values, same size as phas/pow but with the first
%          dimension collapsed to 1.
%
% NOTES
%   - No NaN-handling beyond what MATLAB mean() does by default.
%   - Designed to be MEX-friendly: no loops, no I/O, pure arithmetic.
%
% The first dimension is reduced to one. Trailing channel, frequency or
% trial axes retain their original order. Weight rescaling in robust mode
% keeps large finite means representable.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.


% Basic checks
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,0); %#ok<NASGU>
end
if ~isequal(size(phas), size(pow))
    error('mvl_vec: phas and pow must have the same size');
end
if ~isreal(phas)
    error('mvl_vec: phas must be real-valued (angles in radians)');
end
if ~isreal(pow)
    error('mvl_vec: pow must be real-valued');
end
sz = size(phas);
% Number of samples along first dimension
nSamples = sz(1);
if nSamples < 1
    error('mvl_vec: first dimension must have at least one sample');
end

% Number of variables = product of trailing dimensions
nVars = prod(sz(2:end));

% Cast to double for numerical stability / MEX friendliness
phas_d = double(phas);
pow_d  = double(pow);

% Reshape to [nSamples x nVars]
phas_mat = reshape(phas_d, [nSamples, nVars]);
pow_mat  = reshape(pow_d,  [nSamples, nVars]);

% Complex weighted vectors
% Scale each series before summing, so a representable mean of large
% amplitudes does not overflow. Magnitude is homogeneous in the weights.
if hnf_arithmetic_enabled()
    scale = max(abs(pow_mat),[],1);
    scale(scale == 0) = 1;
    z = bsxfun(@rdivide,pow_mat,scale) .* exp(1i .* phas_mat);

    % Average across samples (first dimension)
    z_mean = mean(z, 1);                  % [1 x nVars]

    % MVL is magnitude of the mean vector
    mvl_vec = scale .* abs(z_mean);                % [1 x nVars]
else
    mvl_vec = abs(sum(pow_mat .* exp(1i .* phas_mat),1) ./ nSamples);
end

% Reshape back to original trailing dimensions
out_sz    = sz;
out_sz(1) = 1;
mvl       = reshape(mvl_vec, out_sz);

end
