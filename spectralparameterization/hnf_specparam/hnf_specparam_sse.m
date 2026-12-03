function loss = hnf_specparam_sse(residual, differences, weight, varargin)
% Weighted sum of squared real residuals and optional center/height penalties.
%
% residual contains the real fit errors; differences optionally contains
% peak-center and peak-height deviations from guesses. Return their scalar
% sum of squares with the supplied nonnegative penalty weight.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
if ~isempty(varargin)
    [~,~,guard] = hnf_arithmetic_arguments(varargin,3,0); %#ok<NASGU>
end
residual = residual(:);
raw = sum(residual.*residual);
loss = raw;
if ~isempty(differences)
    penalty = sum(differences.*differences,1);
    loss = loss + weight*penalty(1) + weight*penalty(2);
end
if ~isfloat(raw) || ~isreal(loss) || ~isfinite(loss), return; end
% If the summed squares exceed n*realmin, terms that round to zero can
% affect at most the last bit. Ordinary spectral residuals take this path.
tiny = realmin(class(raw));
rescue = raw <= numel(residual)*tiny && any(residual);
if ~isempty(differences)
    rescue = rescue || any(penalty <= size(differences,1)*tiny & any(differences,1));
end
if ~rescue || ~hnf_arithmetic_enabled(), return; end
% The largest weighted residual sets common units for all three groups.
% Restore the scale only after combining groups, so subnormal losses round once.
scale = max(abs(residual));
if isempty(scale), scale = 0; end
if ~isempty(differences)
    rootWeight = sqrt(weight);
    scale = max(scale,rootWeight*max(abs(differences(:))));
end
if scale == 0, return; end
normalized = residual/scale;
squares = sum(normalized.*normalized);
if ~isempty(differences)
    normalized = (differences(:)/scale)*rootWeight;
    squares = squares + sum(normalized.*normalized);
end
loss = scale*(scale*squares);
end
