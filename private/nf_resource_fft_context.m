function context = nf_resource_fft_context()
% Keep FFT timings tied to the runtime's planner and visible thread settings.
%
% Read the available FFT planning mode and thread count without changing them. Leave
% unavailable details empty.
context=struct('planner','','threads',[]);
try, context.planner=fftw('planner'); catch, end
if exist('OCTAVE_VERSION','builtin')
    try, context.threads=fftw('threads'); catch, end
end
end
