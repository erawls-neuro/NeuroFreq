function valid = hnf_has_xyz(chanloc)
% HNF_HAS_XYZ  Test for three finite scalar Cartesian coordinates on a channel location.
%
% Require a nonzero Cartesian vector with finite coordinates for one electrode before
% computing a usable spatial direction.
valid = isfield(chanloc, 'X') && isfield(chanloc, 'Y') && ...
    isfield(chanloc, 'Z');
if ~valid
    return
end
coordinates = [chanloc.X chanloc.Y chanloc.Z];
valid = isnumeric(coordinates) && isreal(coordinates) && ...
    numel(coordinates) == 3 && all(isfinite(coordinates)) && ...
    norm(double(coordinates)) > 0;
end
