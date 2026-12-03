function X = hnf_design_obs_first(X, nObs, caller)
% Match a numeric map axis to the number of design rows. Keep an
% already-matching first axis. Otherwise require exactly one match,
% preserving the relative order of all remaining axes.

if isempty(X) == 1
    error([caller ':BadData'], 'dataX is empty.');
end

if isnumeric(X) == 0
    error([caller ':BadData'], 'dataX must be numeric in numeric path.');
end

if size(X, 1) == nObs
    return
end

nd = ndims(X);

matchDims = find(size(X) == nObs);

if isempty(matchDims) == 1
    error([caller ':ObsMismatch'], ...
        'Could not find an observation dimension matching nObs=%d in dataX.', nObs);
end

if numel(matchDims) > 1
    error([caller ':ObsAmbiguous'], ...
        'Multiple dimensions match nObs=%d in dataX; cannot auto-permute safely.', nObs);
end

dObs = matchDims(1);

perm = 1:nd;
perm(dObs) = [];
perm = [dObs perm];

X = hnf_arithmetic_compute('permute',X, perm);

end
