function res = hnf_compute_GD(topografie, canali, num_componenti, varargin)
% HNF_COMPUTE_GD  Computes the Generic Discontinuity spatial feature.
%
% Usage:
%   res = hnf_compute_GD(topografie, canali, num_componenti);
%
% Inputs:
%   topografie     - Real IC topographies, components x channels.
%   canali         - Channel locations, in the SAME order as map columns.
%                    Each channel requires finite scalar X, Y, Z values.
%   num_componenti - Number of components to evaluate.
%
% Output:
%   res            - One GDSF value per component (row vector).
%
% Internal test modification, 2026-09-10:
%   Implement Mognon et al. (2011), p. 233, Eq. 8 using all other channels,
%   include every electrode in the maximum, and exclude self by index.
%   Preserve exp(-distance) in the supplied coordinate units and the original
%   mean(weight .* topography), i.e. divide by N-1, NOT sum(weight).
%   This changes the feature relative to the released ten-neighbor code.
%
% Append 'arithmetic','standard' to use conventional arithmetic in this call and its helpers.
%
% Compare each component's map value at an electrode with the distance-weighted
% neighborhood values and retain the largest absolute discrepancy. Weights depend on
% the units supplied in X, Y and Z.

[~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,3,0); %#ok<NASGU>
nChan = numel(canali);
if nChan < 2
    error('compute_GD_feat:TooFewChannels', ...
        'GDSF requires at least two channel locations.');
end
if size(topografie, 2) ~= nChan
    error('compute_GD_feat:ChannelMismatch', ...
        ['Topography columns and channel locations must match. ' ...
        'Apply any channel subset to both, in the same order.']);
end
% Reject missing coordinates before concatenation can discard empty entries.
coordinates = [{canali.X}, {canali.Y}, {canali.Z}];
if any(~cellfun(@(v) isnumeric(v) && isreal(v) && isscalar(v) && ...
        isfinite(v), coordinates))
    error('compute_GD_feat:InvalidCoordinates', ...
        'Each channel must have finite, real scalar X, Y, Z coordinates.');
end
xpos = [canali.X]; ypos = [canali.Y]; zpos = [canali.Z];
pos = [xpos', ypos', zpos'];
maps = double(topografie(1:num_componenti,:));
difference = zeros(num_componenti,nChan);
for el = 1:nChan
    delta = double(pos) - double(pos(el,:));
    dist = hnf_robnorm(delta,2,'includenan');
    others = [1:el-1, el+1:nChan];
    weights = exp(-dist(others));
    % Eq. 8 divides by the number of other electrodes, including zero weights.
    neighbors = bsxfun(@times,maps(:,others),weights.');
    difference(:,el) = abs(maps(:,el)-hnf_robmean(neighbors,2,'includenan'));
end
res = max(difference,[],2).';
end
