function seconds = bench_nf_compensated_sum(bin)
% Warm medians for the whole reduction, with identical inputs and output checks.
%
% Point bin at matching compiled kernels. Cancellation fixtures include opposing
% values and a known residual so timing is conditional on retaining the residual.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
oldPath = path; oldRng = rng;
restore = onCleanup(@() restore_state(oldPath,oldRng)); %#ok<NASGU>
addpath(fullfile(root,'helpers','robustarithmetic'), ...
    fullfile(root,'phaseamplitudecoupling','hnf_phaseamplitudecoupling'),bin);
assert(exist('hnf_compsum_mex','file')==3,'Build the NF MEX kernels first.');
previous = hnf_mex_available('scope',struct());
scope = onCleanup(@() hnf_mex_available('scope',previous)); %#ok<NASGU>
rng(226,'twister');
x=randn(8192,32); x=[x;-x;ones(1,32)];
opts=struct('method','compensated');
seconds=zeros(1,2);
for k=1:2
    if k==2, hnf_mex_available('scope',[]); end
    result=hnf_robsum(x,1,opts);
    if k==1, reference=result; else, assert(isequal(result,reference)); end
    assert(max(abs(result-1))<1e-12);
    repeats=zeros(1,7);
    for i=1:numel(repeats)
        timer=tic; hnf_robsum(x,1,opts); repeats(i)=toc(timer);
    end
    seconds(k)=median(repeats);
end
fprintf('Compensated sum, %d-by-%d: M %.3f ms; MEX %.3f ms.\n',size(x),1000*seconds);
end
function restore_state(p,r)
% Restore the pre-benchmark path and random generator state after success or an
% assertion failure.
path(p); rng(r);
end
