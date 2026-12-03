function value = stat_choice(value, choices, name)
% Validate a case-sensitive statistical policy. Scalar strings are converted
% to character rows for comparison against the caller's list of accepted
% choices.
if isstring(value) && isscalar(value), value = char(value); end
if ~ischar(value) || ~isrow(value) || ~any(strcmp(value,choices))
    error('hnf:statistics:OptionValue', 'Invalid %s option.', name);
end
end
