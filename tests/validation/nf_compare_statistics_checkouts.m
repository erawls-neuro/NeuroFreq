function nf_compare_statistics_checkouts(action,first,second)
% NF_COMPARE_STATISTICS_CHECKOUTS  Compare complete TFCE results and RNG state.
%
% In two separate fresh sessions of the SAME interpreter and BLAS, add the
% development checkout's tests/validation directory to the path. Run one
% capture per session, using separate MAT files outside both checkouts.
%
%   nf_compare_statistics_checkouts('capture',referenceRoot,referenceMat)
%   nf_compare_statistics_checkouts('capture',candidateRoot,candidateMat)
%   nf_compare_statistics_checkouts('compare',referenceMat,candidateMat)
%
% capture invokes the public scientific entry points with default CPU policy.
% Octave also exercises its serial execution of parfor. MATLAB's actual
% workers use different streams; test_nf_parallel_statistics_modes covers
% their arithmetic selection separately. No real recordings are required.
if strcmp(action,'compare')
    a = load(first,'cases','states','matrices','interpreter');
    b = load(second,'cases','states','matrices','interpreter');
    assert(strcmp(a.interpreter,b.interpreter),'Use the same interpreter version.');
    assert(isequaln(a.cases,b.cases),'One or more statistical result structures differ.');
    assert(isequaln(a.states,b.states),'One or more final random stream states differ.');
    assert(isequaln(a.matrices,b.matrices),'Linear algebra results or diagnostics differ.');
    fprintf('Matched %d TFCE results and RNG states and %d linear algebra cases.\n', ...
        numel(a.cases),numel(a.matrices));
    return
end
assert(strcmp(action,'capture'),'Expected capture or compare.');
originalPath = path;
originalRng = rng;
restorePath = onCleanup(@() path(originalPath)); %#ok<NASGU>
restoreRng = onCleanup(@() rng(originalRng)); %#ok<NASGU>
for folder = {'','statistics','statistics/hnf_statistics','helpers/robustarithmetic', ...
        'helpers/octavecompat','setutilities/hnf_setutilities', ...
        'phaseamplitudecoupling/hnf_phaseamplitudecoupling'}
    addpath(fullfile(first,folder{1}));
end
rng(94785,'twister');
n = 10;
y = randn(n,4);
x = randn(n,1);
design = [ones(n,1) x];
y(1,1) = 10;
trial = struct('scale','singletrial','ntrls',n,'power',reshape(y',[1,2,2,n]), ...
    'times',[1 2],'freqs',[2 4]);
average = struct('scale','avg','nf_stats_subject_first',true,'conds',{{'once','twice'}}, ...
    'times',[1 2],'freqs',[2 4],'power',reshape([y,y+.5],[n,1,2,2,2]));
cases = {};
states = {};
for mode = {'robust','standard'}
    for parallel = 0:double(exist('OCTAVE_VERSION','builtin')~=0)
        opt = {3,parallel,'arithmetic',mode{1}};
        tests = {@() nf_onesample_TFCE(y,0,[],[],[],opt{:}), ...
            @() nf_indsamples_TFCE(y(1:4,:),y(5:end,:),[],[],[],opt{:}), ...
            @() nf_glm_TFCE(y,design,[],[],[],opt{:}), ...
            @() nf_corr_TFCE(y,x,[],[],[],opt{:}), ...
            @() nf_corr_TFCE(trial,x,[],[],[],opt{:}), ...
            @() nf_glm_TFCE(average,design,[],[],[],opt{:})};
        for i = 1:numel(tests)
            rng(1234567+i,'twister');
            cases{end+1} = tests{i}(); %#ok<AGROW>
            states{end+1} = rng; %#ok<AGROW>
        end
    end
end
% Exercise QR/SVD reconstruction, whitening and reduction reordering in
% both precisions. Retain every diagnostic output alongside the matrices.
matrices = {};
for cls = {'double','single'}
    A = cast(reshape(sin(1:72),12,6),cls{1});
    A(:,6) = A(:,2);
    Y = cast(reshape(cos(1:36),12,3),cls{1});
    C = (A.'*A) + eye(6,cls{1});
    for mode = {'robust','standard'}
        args = {'arithmetic',mode{1}};
        [P,pi] = hnf_robpinv(A,struct('ridge',.01),args{:});
        % The old Octave release cannot construct the augmented identity
        % for a standard-mode ridge. Its unregularized result is comparable.
        ridge = .01*strcmp(mode{1},'robust');
        [B,rc,isSvd,bi] = hnf_robols(A,Y,struct('ridge',ridge),args{:});
        [W,wi,CU] = hnf_robwhiten(C,struct('method','zca'),args{:});
        out = hnf_robmean(reshape(A,[3 4 6]),2,args{:});
        matrices(end+1:end+4) = {{P,pi},{B,rc,isSvd,bi},{W,wi,CU},out}; %#ok<AGROW>
    end
end
interpreter = version; %#ok<NASGU>
save(second,'cases','states','matrices','interpreter','-v7');
end
