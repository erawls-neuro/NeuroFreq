function result = bench_nf_signal()
% Warm, single-process benchmarks of TF, spectral and PAC public work.
% Add NeuroFreq source paths and optionally a freshly built native directory.
%
% Returns measured timings for the generated signal fixtures. Hardware and runtime
% settings affect these end-to-end results.
oldRng = rng;
restore = onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(431);
data = randn(4,512,6);
f = linspace(1,55,96);
y = 2-log10(12+f.^1.8)+.01*sin(f);
tf = struct('power',repmat(reshape(y,1,96,1),[8 1 120]), ...
    'nsensor',8,'ntrls',1,'freqs',f,'scale','log10');
ph = rand(128,12)*2*pi-pi;
amp = rand(128,12);
metrics = {'cwt','knee','fixed','mvlz'};
calls = {@() nf_cwt(data,128), ...
         @() nf_specparam(y,f,'aPeriodicMode','knee','maxPeaks',0), ...
         @() nf_tfspecparam(tf,'maxPeaks',0), ...
         @() hnf_pac_permutation_z(ph,amp,hnf_mvl_vec(ph,amp),40,'mvl',0,true,true)};
for k = 1:numel(calls)
    run = calls{k};
    run();
    times = zeros(1,7);
    for j = 1:7
        startTime = tic;
        run();
        times(j) = toc(startTime);
    end
    result.(metrics{k}) = median(times);
end
end
