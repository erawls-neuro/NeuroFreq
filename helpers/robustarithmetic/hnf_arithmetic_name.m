function name = hnf_arithmetic_name(enabled)
% HNF_ARITHMETIC_NAME  Pass the resolved arithmetic selection to a worker.
if enabled
    name = 'robust';
else
    name = 'standard';
end
end
