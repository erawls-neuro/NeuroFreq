function [useGPU, device, unavailable] = hnf_gpu_execution(input, environment)
% Select a backend without initializing the GPU for the default host path.
%
% Return useGPU, the selected MATLAB device handle (empty on CPU), and a
% diagnostic string when an explicit device request must fall back. A
% CPU-only NF policy overrides both input residency and the legacy GPU
% preference.
if ~(ischar(environment) || (isstring(environment) && isscalar(environment))) || ...
        ~any(strcmpi(environment,{'auto','cpu','gpu'}))
    error('NeuroFreq:InvalidExecutionEnvironment','Use auto, cpu or gpu.');
end
resident = isa(input,'gpuArray');
device = [];
unavailable = '';
useGPU = strcmpi(environment,'gpu') || (resident && strcmpi(environment,'auto'));
if useGPU && ~nf_compute('enabled')
    % The machine configuration and any enclosing CPU reference scope take
    % priority over a legacy request to use MATLAB's GPU runtime.
    useGPU = false;
    if strcmpi(environment,'gpu')
        unavailable = 'NF resource policy selects CPU execution.';
    end
elseif useGPU && exist('OCTAVE_VERSION','builtin')
    useGPU = false;
    unavailable = 'Octave uses the CPU FFT backend.';
elseif useGPU
    try
        device = gpuDevice();
    catch err
        if resident, rethrow(err); end
        useGPU = false;
        unavailable = err.message;
    end
end
end
