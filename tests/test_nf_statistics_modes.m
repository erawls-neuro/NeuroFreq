function test_nf_statistics_modes(withLME)
% Both modes preserve statistic, coefficient layout and permutation design.
% Passing true also checks Gaussian mixed models against a balanced reference.
if nargin < 1, withLME = false; end
rng(47);
n = 16; x = randn(n,1); D = randn(n,3) + 0.3*x; G = [ones(n,1),x];
refB = G \ D;
refSE = sqrt(diag(inv(G'*G)) * (sum((D-G*refB).^2,1)/(n-2)));
refT = refB ./ refSE;
refSingle = mean(D,1) ./ (std(D,0,1)/sqrt(n));
A = D(1:7,:); B = D(8:end,:);
refWelch = (mean(A,1)-mean(B,1))./sqrt(var(A,0,1)/7+var(B,0,1)/9);
refR = corrcoef([x D]); refR = refR(1,2:end);
initialMode = hnf_arithmetic_enabled();
for mode = [false true]
    for parallel = 0:1
        rng(13);
        result = nf_glm_TFCE(D,G,[],[],[],2,parallel,'arithmetic',hnf_arithmetic_name(mode));
        assert(max(abs(result.tstat(:)-refT(:))) < 1e-10);
        assert(max(abs(result.beta(:)-refB(:))) < 1e-10);
        result = nf_onesample_TFCE(D,0,[],[],[],2,parallel,'arithmetic',hnf_arithmetic_name(mode));
        assert(max(abs(result.tstat(:)-refSingle(:))) < 1e-10);
        result = nf_indsamples_TFCE(A,B,[],[],[],2,parallel,'arithmetic',hnf_arithmetic_name(mode));
        assert(max(abs(result.tstat(:)-refWelch(:))) < 1e-10);
        result = nf_corr_TFCE(D,x,[],[],[],2,parallel,'arithmetic',hnf_arithmetic_name(mode));
        assert(max(abs(result.corrcoef(:)-refR(:))) < 1e-10);
        assert(all(result.p_vals(:)>=1/3 & result.p_vals(:)<=1));
    end
    % This estimator down-weights outliers in both arithmetic modes.
    xp=(1:10)'; yp=[3.1;5.2;6.9;9.1;11;12.9;15.2;17.1;19;5];
    b = hnf_robustfit(xp,yp,'arithmetic',hnf_arithmetic_name(mode));
    assert(abs(b(2)-1.9947584179332)<2e-8);
    tf = struct('power',reshape(yp,[1 1 1 10]),'times',0,'freqs',10);
    tf.scale = 'singletrial';
    applied = nf_tfstats_apply(tf,@(ignored) hnf_arithmetic_enabled(),'arithmetic',hnf_arithmetic_name(mode));
    assert(applied.results.power.power.tfce{1}==mode);
    robust = nf_stregress(tf,xp,'method','robust','arithmetic',hnf_arithmetic_name(mode),'progress',0,'permutations',0);
    assert(abs(robust.power.corrcoef - b(2)*std(xp)/std(yp)) < 2e-8);
    % Callback executes inside the requested scope. A nested override and
    % an error must leave the mode chosen by its caller intact.
    scoped(mode);
    assert(hnf_arithmetic_enabled()==initialMode);
end

% The conventional one-minus-CDF algorithm loses this small tail. The
% direct survival quantile is finite. Both use the two-sided normal law.
assert(isinf(hnf_stats_zfromp(1e-30,'arithmetic','standard')));
assert(abs(hnf_stats_zfromp(1e-30,'arithmetic','robust')-11.52388357738025)<1e-10);
lastP = realmin*eps;
lastZ = hnf_stats_zfromp(lastP,'arithmetic','robust');
% The log survival equation remains testable when p/2 rounds to zero.
assert(abs(log(erfcx(lastZ/sqrt(2)))-lastZ^2/2-log(lastP)) < 2e-12);
% Independent high-precision roots of erfc(z/sqrt(2)) = 2^e, for
% e = -1074, -1073 and -1050. Exercise several subnormals in one call.
subZ = hnf_stats_zfromp([lastP,2*lastP,2^-1050],'arithmetic','robust');
assert(max(abs(subZ - [38.485408335567342,38.467405617144346,38.050995558843040])) < 2e-13);
tiny = [-3;-.5;1;2.5;4;7]*1e-220;
signs = ones(size(tiny));
ordinary = mean(tiny)/(std(tiny)/sqrt(numel(tiny)));
observed = hnf_permuted_t_map(tiny,signs,true,'arithmetic','standard');
assert(isequaln(observed,ordinary));
assert(abs(hnf_permuted_t_map(tiny,signs,false,'arithmetic','robust') ...
    - mean(tiny/1e-220)/(std(tiny/1e-220)/sqrt(numel(tiny))))<1e-12);
% A huge-unit predictor causes the unscaled design's native rank test to
% drop the intercept. Equilibrated columns retain the estimable model.
Xbig = [G(:,1),G(:,2)*1e200];
g = nf_glm_TFCE(D,Xbig,[],[],[],1,0,'arithmetic','robust');
assert(max(abs(g.tstat(:)-refT(:)))<1e-10);
try
    nf_glm_TFCE(D,Xbig,[],[],[],1,0,'arithmetic','standard');
    error('test:MissingError','Expected conventional rank deficiency');
catch err
    assert(strcmp(err.identifier,'NeuroFreq:InvalidGLM'));
end
assert(hnf_arithmetic_enabled()==initialMode);

if withLME
    % Balanced within-subject centered predictor: the common fixed slope
    % equals mean of the individual OLS slopes even with an intercept
    % covariance. The constrained fit is identical in either mode.
    subject = repelem((1:10)',6);
    x = repmat((-2.5:2.5)',10,1); i = (1:60)';
    y = .7*x + sin(subject) + .25*cos(2.1*i);
    expected = sum(x.*y)/sum(x.^2);
    T = table(subject,x,'VariableNames',{'subject','x'});
    for mode=[false true]
        r=nf_lme_TFCE(y,T,[],[],[],1,0,'arithmetic',hnf_arithmetic_name(mode));
        assert(abs(r.beta-expected)<2e-8);
        assert(isfinite(r.tstat) && r.p_vals>=.5 && r.p_vals<=1);
        T2=nf_makefactorialdesign(T,'standardize',true,'arithmetic',hnf_arithmetic_name(mode));
        assert(max(abs(T2-(x-mean(x))/std(x)))<1e-12);
    end
end
end

function scoped(mode)
[~,scope]=hnf_arithmetic_scope({'arithmetic',hnf_arithmetic_name(mode)}); %#ok<ASGLU>
assert(hnf_arithmetic_enabled()==mode);
default = hnf_stats_zfromp(1e-30);
assert(isfinite(default)==mode);
explicit = hnf_stats_zfromp(1e-30,'arithmetic',hnf_arithmetic_name(~mode));
assert(isfinite(explicit)~=mode && hnf_arithmetic_enabled()==mode);
try
    hnf_lsreg_pinv([1;2;3],[1;1;1],'arithmetic',hnf_arithmetic_name(~mode));
    error('test:MissingError','Expected constant design diagnostic');
catch err
    assert(strcmp(err.identifier,'NeuroFreq:InvalidStandardizedDesign'));
end
assert(hnf_arithmetic_enabled()==mode);
end
