function yes = hnf_mex_load_error(err)
% HNF_MEX_LOAD_ERROR    Classify a loader exception for interpreted retry.
% err is the exception raised by invoking a locally selected binary. Return
% a scalar logical for MATLAB's invalid-MEX identifier or an Octave loader
% diagnostic. A missing runtime/link library can prevent loading an otherwise valid MEX.
% Native argument, allocation, and algorithm errors must reach their caller.
yes = strcmpi(err.identifier,'MATLAB:invalidMEXFile') || ...
    (exist('OCTAVE_VERSION','builtin') && ~isempty(regexp(err.message, ...
        '(failed to load|failed to install|cannot open shared object file|invalid ELF header|undefined symbol:)', ...
        'once')));
end
