# Two-peak spectral fit

A 96-bin spectrum contained Gaussian peaks at 12 and 28 Hz above a fixed aperiodic background. The public `nf_specparam` fit converged to centers of 11.80 and 28.28 Hz with both implementations. The fitted spectra agreed exactly. An untimed profile counted 261 calls to the compiled peak objective.

| Peak objective | Median over five fits | Individual elapsed seconds |
| --- | ---: | --- |
| M-file | 0.0710211 s | 0.075074, 0.075277, 0.068262, 0.070481, 0.071021 |
| Compiled | 0.0176499 s | 0.018337, 0.017650, 0.018142, 0.017536, 0.016704 |

The compiled objective gave a 4.02-fold speedup for this fit on GNU Octave 9.4. All other native kernels were disabled. Each policy had one warm-up and the measurement order alternated. Run the following from the project root in a fresh session with `bin` set to the absolute directory of the locally compiled kernels.

```matlab
root = pwd;
addpath(root,genpath(fullfile(root,'helpers')),genpath(fullfile(root,'spectralparameterization')), ...
    genpath(fullfile(root,'phaseamplitudecoupling')),bin);
kernel = 'hnf_peak_objective_mex';
assert(strcmp(which(kernel),fullfile(bin,[kernel '.' mexext])));
policies = {struct(),struct(kernel,which(kernel))};
previous = hnf_mex_available('scope',struct());
f = linspace(1,55,96);
y = 2-1.2*log10(f)+0.65*exp(-0.5*((f-12)/1.7).^2)+0.4*exp(-0.5*((f-28)/2.4).^2);
fit = @() nf_specparam(y,f,'aPeriodicMode','fixed','maxPeaks',2, ...
    'minPeakHeight',0.1,'optim',0,'arithmetic','robust');
t = zeros(2,5);
for rep = 0:5
    for backend = 1+mod((0:1)+rep,2)
        hnf_mex_available('scope',policies{backend});
        clock = tic; v = fit(); elapsed = toc(clock);
        if rep > 0, t(backend,rep) = elapsed; end
        if rep == 0 && backend == 1, ref = v; end
        assert(isequal(size(v.peakParms),[2 3]));
        assert(max(abs(v.peakParms(:)-ref.peakParms(:))) < 1e-7);
        assert(max(abs(v.modelFit(:)-ref.modelFit(:))) < 1e-7);
    end
end
hnf_mex_available('scope',policies{2});
profile clear; profile on; v = fit(); profile off;
info = profile('info');
calls = sum([info.FunctionTable(strcmp({info.FunctionTable.FunctionName},kernel)).NumCalls]);
assert(calls > 0);
disp(calls); disp(median(t,2)); disp(v.peakParms);
hnf_mex_available('scope',previous);
```
