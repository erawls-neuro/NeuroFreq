function test_nf_specparam_bisquare()
% TEST_NF_SPECPARAM_BISQUARE Exercise estimator selection through both NF APIs.
% Spectrum inputs are log10 power. The TF checks deliberately supply linear
% power with an additional field so both parameter-saving worker paths run.
root = fileparts(fileparts(mfilename('fullpath')));
oldPath = path;
cleanup = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(genpath(fullfile(root,'spectralparameterization')));
addpath(fullfile(root,'statistics','hnf_statistics'));
addpath(fullfile(root,'helpers','robustarithmetic'));

f = 1:60;
fixed = 2-1.3*log10(f);
knee = 2-log10(15+f.^1.4);
for arithmetic = {'standard','robust'}
    num = {'arithmetic',arithmetic{1}};
    for background = {'fixed','knee'}
        mode = background{1};
        if strcmp(mode,'fixed'), truth = fixed; else, truth = knee; end
        opt = [{'aPeriodicMode',mode,'maxPeaks',0}, num];
        y = truth + .002*sin(f);
        y([4 13 44]) = y([4 13 44])+[1.4 -1.2 1.0];
        legacy = nf_specparam(y,f,opt{:});
        ols = nf_specparam(y,f,opt{:},'apRegression','ols');
        bisq = nf_specparam(y,f,opt{:},'apRegression','bisquare');
        assert(isequaln(legacy,ols)); % the omitted estimator retains old behavior
        assert(strcmp(bisq.options.apRegression,'bisquare'));
        assert(max(abs(bisq.aPeriodicFit-truth)) < .01);
        assert(norm(bisq.aPeriodicFit-truth) < norm(ols.aPeriodicFit-truth)/3);
        if strcmp(mode,'fixed')
            ref = hnf_robustfit(-log10(f(:)),y(:),num{:});
            assert(norm(ref-bisq.aperiodicParms(:)) < 1e-11);
        else
            assert(abs(bisq.aperiodicParms(2)-15) < 1);
        end
        tf = struct('power',repmat(10.^y(:),1,2), ...
            'otherpower',repmat(10.^y(:),1,2),'nsensor',1,'ntrls',1, ...
            'freqs',f,'scale','linear');
        tf = nf_tfspecparam(tf,opt{:},'apRegression','bisquare','FoD','fit');
        assert(strcmp(tf.specparam.options.apRegression,'bisquare'));
        difference = reshape(tf.power_ap,[],2)-bisq.aPeriodicFit(:);
        assert(max(abs(difference(:))) < 1e-6);
        assert(max(abs(tf.power_ap(:)-tf.otherpower_ap(:))) < 1e-8);
        assert(all(tf.power_osc(:)==0));
    end
end

% Peaks still use their original optimizer. Independently re-fit the
% peak-subtracted spectrum to verify the final background retained bisquare.
y = fixed + .55*exp(-.5*((f-10)/1.5).^2) + .001*cos(f);
y(48) = y(48)-.7;
out = nf_specparam(y,f,'apRegression','bisquare','maxPeaks',1,'optim',0);
assert(size(out.peakParms,1)==1 && abs(out.peakParms(1,1)-10) < .4);
post = nf_specparam(y-out.PeriodicFit,f,'apRegression','bisquare','maxPeaks',0);
assert(max(abs(post.aPeriodicFit-out.aPeriodicFit)) < 1e-8);
try
    nf_specparam([1 2],[1 2],'apRegression','bisquare');
    error('test:ExpectedError','Expected failure for a saturated bisquare fit.');
catch err
    assert(strcmp(err.identifier,'NeuroFreq:BisquareDegreesOfFreedom'));
end
end
