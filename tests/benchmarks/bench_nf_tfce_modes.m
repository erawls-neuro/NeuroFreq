function times = bench_nf_tfce_modes(root,bin)
% Compare arithmetic modes and cluster backends through nf_onesample_TFCE.
% Build the current hnf_tfce_clusters_mex in BIN for this runtime first.
% Returned seconds are indexed by arithmetic (conventional, robust), cluster
% backend (interpreted, native), and measured repeat. The other kernels
% remain disabled so that each within-mode comparison isolates the cluster.
%
% Use one fixed permutation design in each backend comparison. Array dimensions
% preserve arithmetic mode, clustering implementation and repeat.
savedPath = path;
savedRng = rng;
addpath(root,genpath(fullfile(root,'helpers')),genpath(fullfile(root,'statistics')), ...
    fullfile(root,'phaseamplitudecoupling','hnf_phaseamplitudecoupling'),bin);
savedPolicy = hnf_mex_available('scope',struct());
guard = onCleanup(@() restore(savedPath,savedRng,savedPolicy)); %#ok<NASGU>
if exist('OCTAVE_VERSION','builtin'), pkg load statistics; end
kernel = fullfile(bin,['hnf_tfce_clusters_mex.' mexext]);
assert(strcmp(which('hnf_tfce_clusters_mex'),kernel),'Supply an ABI-local kernel directory.');
policies = {struct(),struct('hnf_tfce_clusters_mex',kernel)};
rng(2401,'twister');
x = randn(40,24,96);
x(:,8:11,40:49) = x(:,8:11,40:49)+.5;
x(:,16:19,54:62) = x(:,16:19,54:62)-.6;
times = zeros(2,2,3);
for rep = 0:3
    % Rotate the four policies so that each occupies each slot once.
    for index = 1+mod((0:3)+rep,4)
        [mode,backend] = ind2sub([2 2],index);
        robust = mode == 2;
        hnf_mex_available('scope',policies{backend});
        rng(1960,'twister');
        clock = tic;
        evalc('value=nf_onesample_TFCE(x,0,[],1:24,1:96,20,0,''arithmetic'',hnf_arithmetic_name(robust));');
        elapsed = toc(clock);
        next = rand(1,8);
        if rep > 0, times(mode,backend,rep) = elapsed; end
        if rep == 0 && index == 1
            reference = value;
            expectedNext = next;
        else
            assert(isequaln(reference.p_vals,value.p_vals) && isequal(expectedNext,next));
            assert(max(abs(reference.tstat(:)-value.tstat(:))) < 2e-12);
        end
    end
end
for mode = 1:2
    fprintf('arithmetic=%s, 40x24x96, 20 permutations: M %.7fs, cluster MEX %.7fs\n', ...
        hnf_arithmetic_name(mode==2),median(times(mode,1,:)),median(times(mode,2,:)));
end
end

function restore(savedPath,savedRng,savedPolicy)
% Reinstate the saved native dispatch settings, RNG and path after either benchmarking
% or a failed parity check.
hnf_mex_available('scope',savedPolicy);
rng(savedRng);
path(savedPath);
end
