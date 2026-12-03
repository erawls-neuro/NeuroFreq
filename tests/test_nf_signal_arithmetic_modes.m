function test_nf_signal_arithmetic_modes()
% Public options, nested worker dispatch, conventional formulas and range.
%
% Use seeded signal fixtures and compare reconstructed conventional formulas with the
% public transform and coupling outputs.
root = fileparts(fileparts(mfilename('fullpath')));
oldPath = path;
state = rng;
cleanup = onCleanup(@() restore(oldPath,state)); %#ok<NASGU>
for name = {'timefrequency','phaseamplitudecoupling','spectralparameterization','setutilities'}
    addpath(genpath(fullfile(root,name{1})));
end
addpath(root,fullfile(root,'helpers','robustarithmetic'));
Fs = 128;
t = (0:255)/Fs;
x = cos(2*pi*8*t);
eeg = struct('data',x,'srate',Fs,'times',1000*t,'nbchan',1, ...
    'xmin',0,'xmax',t(end),'chanlocs',[]);
% Every transform accepts a named override without filling optional slots.
methods = {'stft','wavelet','stransform','ridbinomial','ridbornjordan','ridrihaczek', ...
    'filterhilbert','demodulation'};
if exist('OCTAVE_VERSION','builtin') || (exist('cwt','file') && license('test','Wavelet_Toolbox'))
    methods{end+1} = 'cwt';
end
for k = 1:numel(methods)
    opts = {'method',methods{k},'freqs',[8 12],'cycles',[3 5],'order',2};
    a = nf_tftransform(eeg,opts{:},'arithmetic','robust');
    b = nf_tftransform(eeg,'arithmetic','standard',opts{:});
    assert(isequal(a.freqs,b.freqs) && isequal(a.times,b.times));
    assert(max(abs(a.power(:)-b.power(:))) <= 3e-6*max(1,max(abs(a.power(:)))));
end
% A direct or inherited off switch squares STFT coefficients in single.
eeg.data = single(1e25*x);
a = nf_tftransform(eeg,'method','stft','window',1,'arithmetic','standard');
b = nf_stft(eeg.data,Fs,1,80,1,false,'arithmetic','standard');
c = nf_stft(eeg.data,Fs,1,80,1,false,'arithmetic','robust');
assert(isinf(a.power(9,1)) && isinf(b.power(9,1)) && isfinite(c.power(9,1)));
% Guard cleanup after a nested exception and after overriding an outer mode.
[~,outer] = hnf_arithmetic_scope({'arithmetic','standard'}); %#ok<ASGLU>
a = nf_stft(eeg.data,Fs,1,80,1,'arithmetic','robust');
assert(isfinite(a.power(9,1)) && ~hnf_arithmetic_enabled());
try
    nf_stft(x,Fs,-1,'arithmetic','robust');
    error('test:MissingError','Expected an invalid window error.');
catch err
    assert(~strcmp(err.identifier,'test:MissingError') && ~hnf_arithmetic_enabled());
end
clear outer
assert(hnf_arithmetic_enabled());

samples = [1e154+1e153i,1e154-1e153i,1e154+5e152i,1e154-5e152i];
a = nf_cpm(samples,'TrialDimension',2,'Verbosity','silent','arithmetic','robust');
b = nf_cpm(samples,'TrialDimension',2,'Verbosity','silent','arithmetic','standard');
assert(isfinite(a.total.powerMean) && isinf(b.total.powerMean));
assert(strcmp(b.estimator.numericalEvaluation,'direct_moments'));

f = 1:64;
y = 2-.7*log10(f);
for magnitude = [1,1e240]
    a = nf_specparam(magnitude*y,f,'maxPeaks',0,'arithmetic','robust');
    b = nf_specparam(magnitude*y,f,'arithmetic','standard','maxPeaks',0);
    assert(abs(a.aperiodicParms(2)-b.aperiodicParms(2))/magnitude<1e-12);
    assert(abs(a.RSquare-1)<1e-12);
    assert((magnitude==1 && abs(b.RSquare-1)<1e-12) || (magnitude>1 && ~isfinite(b.RSquare)));
    tf = struct('power',repmat(y(:)*magnitude,1,1024),'nsensor',1,'ntrls',1, ...
        'freqs',f,'scale','log10');
    a = nf_tfspecparam(tf,'maxPeaks',0,'arithmetic','robust');
    b = nf_tfspecparam(tf,'maxPeaks',0,'arithmetic','standard');
    assert(all(abs(a.specparam.rsquare(:)-1)<1e-12));
    assert((magnitude==1 && all(abs(b.specparam.rsquare(:)-1)<1e-12)) || ...
        (magnitude>1 && all(~isfinite(b.specparam.rsquare(:)))));
end
% Force both compact-fit parfor bodies. Extra power fields omit fit metrics.
f = 1:24;
y = 2-log10(3+f.^1.5);
tf = struct('power',y(:),'otherpower',y(:),'nsensor',1,'ntrls',1, ...
    'freqs',f,'scale','log10');
for mode = {'standard','robust'}
    fit = nf_tfspecparam(tf,'maxPeaks',0,'aPeriodicMode','knee', ...
        'FoD','fit','arithmetic',mode{1});
    assert(fit.specparam.rsquare > .999);
    assert(max(abs(fit.power_ap(:)-fit.otherpower_ap(:))) < 1e-10);
end
p = [2 1 5];
assert(isfinite(hnf_expo_function(1e200,p,'arithmetic','robust')));
assert(isinf(hnf_expo_function(1e200,p,'arithmetic','standard')));
assert(hnf_cauchy(1e200,0,1e300,1,'arithmetic','standard')==0);
assert(hnf_cauchy(1e200,0,1e300,1,'arithmetic','robust')>0);

% Sixteen individually unrepresentable 2^-1078 squares sum to 2^-1074.
subnormal = eps(0);
r = pow2(1,-539);
fTiny = ones(1,16);
yTiny = r*fTiny;
for mode = {'standard','robust'}
    selected = mode{1};
    expected = subnormal*strcmp(selected,'robust');
    assert(hnf_error_expo_nk_function([0 0],fTiny,yTiny,'arithmetic',selected)==expected);
    assert(hnf_error_expo_function([0 0 0],fTiny,yTiny,'arithmetic',selected)==expected);
    assert(hnf_error_model_constr([1 0 1],fTiny,yTiny,'arithmetic',selected)==expected);
    assert(hnf_error_model([1 0 1],fTiny,yTiny,[1 0 1],'none','arithmetic',selected)==expected);
end
% No group alone rounds up: eight residual squares provide 1/2 ULP, and
% a weak center penalty contributes 100/1024 ULP. Together they give 1 ULP.
tinyGuess = [pow2(1,-542) 0 1];
yTiny = r*ones(1,8); fTiny = ones(size(yTiny));
assert(hnf_error_model([0 0 1],fTiny,yTiny,tinyGuess,'weak','arithmetic','robust')==subnormal);
assert(hnf_error_model([0 0 1],fTiny,yTiny,tinyGuess,'weak','arithmetic','standard')==0);
if hnf_mex_available('hnf_knee_loss_mex')
    assert(hnf_knee_loss_mex([0 0 0],zeros(1,16),r*ones(1,16))==subnormal);
end
if hnf_mex_available('hnf_peak_objective_mex')
    assert(hnf_peak_objective_mex([0 0 1],fTiny,yTiny,tinyGuess,100,0)==subnormal);
end
% A stored evaluator remembers the mode selected when it was made.
for mode = {'standard','robust'}
    selected = mode{1};
    other = 'standard';
    if strcmp(selected,'standard'), other = 'robust'; end
    [~,outer] = hnf_arithmetic_scope({'arithmetic',other});
    % Force the M callback, including on installations with the knee MEX.
    cache = struct('approvedKneeKernel','');
    loss = hnf_knee_loss(1e200,-998,log(1e200),p,cache,'arithmetic',selected);
    [~,peak] = hnf_fit_peaks(1:3,[0 0 0],0,1,0,[1 1],[],0,'cauchy', ...
        'arithmetic',selected);
    if strcmp(selected,'robust')
        assert(loss(p)<1e-20 && peak(1e200,0,1e300,1)>0);
    else
        assert(isinf(loss(p)) && peak(1e200,0,1e300,1)==0);
    end
    assert(hnf_arithmetic_enabled()==strcmp(other,'robust'));
    clear outer
end
% A frequency column, height rows and widths may broadcast independently.
frequency = [1e200;2e200];
h = [1e300,2e300];
a = hnf_cauchy(frequency,[0 0],h,1,'arithmetic','robust');
b = hnf_cauchy(frequency,[0 0],h,1,'arithmetic','standard');
assert(isequal(size(a),[2 2]) && all(b(:)==0));
expected = [1;.25]*[1e-100,2e-100];
assert(max(abs(a(:)./expected(:)-1))<2e-14);
a = hnf_gaussian([40;41],0,h,[1 1],'arithmetic','robust');
b = hnf_gaussian([40;41],0,h,[1 1],'arithmetic','standard');
expected = exp(log(h)-.5*[40;41].^2);
assert(all(b(:)==0) && max(abs(a(:)./expected(:)-1))<2e-14);
a = hnf_cauchy(single(1e30),single(0),single(1e38),single(1),'arithmetic','robust');
assert(isa(a,'single') && abs(double(a)/1e-22-1)<2e-6);

rng(113);
ph = rand(80,4)*2*pi-pi;
wt = 1+.5*cos(ph);
% An MEX-enabled request in conventional mode must agree with the direct formula.
for native = [false true]
    r = hnf_mvl_kernel(ph,wt,native,'arithmetic','standard');
    expected = abs(sum(wt.*exp(1i*ph),1)/size(wt,1));
    assert(max(abs(r-expected))<1e-15);
    a = hnf_mvl_kernel(zeros(8,1),realmax*ones(8,1),native,'arithmetic','robust');
    b = hnf_mvl_kernel(zeros(8,1),realmax*ones(8,1),native,'arithmetic','standard');
    assert(isfinite(a) && isinf(b));
    for metric = {'mi','erpac','mvl'}
        key = metric{1};
        switch key
            case 'mi', obs = hnf_mi_kernel(ph,wt,4,native);
            case 'mvl', obs = hnf_mvl_kernel(ph,wt,native);
            case 'erpac', obs = hnf_clcorr_kernel(ph,wt,native);
        end
        for cross = [false true]
            rng(16); a = hnf_pac_permutation_z(ph,wt,obs,24,key,4,native,cross,'arithmetic','robust');
            rng(16); b = hnf_pac_permutation_z(ph,wt,obs,24,key,4,native,cross,'arithmetic','standard');
            assert(all(isfinite(a)) && max(abs(a-b))<1e-8);
        end
    end
end
tf=struct('nsensor',1,'ntrls',1,'Fs',Fs,'times',t,'freqs',[4 22], ...
    'scale','log10','power',400*ones(2,numel(t)),'phase',zeros(2,numel(t)));
opts = {'method','MVL','weighting','amplitude','nperm',0};
a = nf_pac(tf,[4 4],[22 22],opts{:},'arithmetic','robust');
b = nf_pac(tf,[4 4],[22 22],opts{:},'arithmetic','standard');
assert(isfinite(a.PAC) && ~isfinite(b.PAC));
fprintf('Signal arithmetic modes passed, including conventional and scaled native dispatch.\n');
end

function restore(p,r)
% Reinstate the original search path and random stream after changing arithmetic and
% dispatch state inside the fixture.
path(p);
rng(r);
end
