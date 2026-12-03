function value = elem_choice(value, choices, id)
% Accept a scalar string or character row, normalize case, and verify
% membership in the operation's enumerated policies. The supplied identifier
% names the operation in validation errors.
if isstring(value) && isscalar(value), value = char(value); end
if ~ischar(value) || ~isrow(value)
    error([id ':Options'],'Policy values must be character rows or scalar strings.');
end
value = lower(value);
if ~any(strcmp(value,choices))
    error([id ':Options'],'Unsupported policy: %s.',value);
end
end
