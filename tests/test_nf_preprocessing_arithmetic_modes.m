function test_nf_preprocessing_arithmetic_modes()
% Exercise the public preprocessing/set routes on ordinary and extreme inputs.
%
% Compare power, ICA centering and rank behavior and translated montages under each
% public arithmetic selection.
saved = rng; cleanup = onCleanup(@() rng(saved)); %#ok<NASGU>
rng(417,'twister');
e.data = randn(3,256,2);
e.nbchan=3; e.pnts=256; e.trials=2; e.srate=128; e.xmin=0; e.xmax=255/128;
e.chanlocs=struct('labels',{'Fz','Cz','Oz'});
reference = nf_eegquality(e,e,'plot',false);
standard = nf_eegquality(e,e,'arithmetic','standard','plot',false);
assert(max(abs(reference.metrics.preclean.psd.channelDb(:)- ...
    standard.metrics.preclean.psd.channelDb(:))) < 1e-10);
assert(abs(reference.metrics.pca.candidatePreRms-standard.metrics.pca.candidatePreRms)<1e-12);

% Mismatched epoch IDs omit the paired covariance fit, leaving the Welch
% and RMS outputs available when ordinary power arithmetic overflows.
loud=e; loud.data=loud.data*1e190; loud.etc.nf_epoch_ids=[1 2];
reordered=loud; reordered.etc.nf_epoch_ids=[2 1];
a=nf_eegquality(loud,reordered,'plot',false,'arithmetic','robust');
b=nf_eegquality(loud,reordered,'plot',false,'arithmetic','standard');
assert(all(isfinite(a.metrics.preclean.psd.channelDb(:))));
assert(any(isinf(b.metrics.preclean.psd.channelDb(:))));
assert(all(isfinite(a.metrics.preclean.artifact.measurements.rmsMicrovolts(:))));
assert(any(isinf(b.metrics.preclean.artifact.measurements.rmsMicrovolts(:))));

% This interpolation has a finite midpoint although the slope overflows.
tf.nsensor=1; tf.ntrls=1; tf.freqs=[1 2]; tf.times=0:1; tf.Fs=1;
tf.power=reshape([-realmax realmax -realmax realmax],[1 2 2]);
r=nf_resample(tf,[],1.5,false,'arithmetic','robust');
s=nf_resample(tf,[],1.5,false,'arithmetic','standard');
expected=interp1([1;2],reshape(tf.power,2,2),1.5,'linear',NaN);
assert(all(r.power(:)==0) && isequaln(s.power(:),expected(:)));

% The regression and decomposition constraints still hold in conventional mode.
tf.ntrls=2; tf.freqs=3; tf.times=0:3; tf.Fs=1; tf.method='cwt'; tf.scale='linear';
tf.power=reshape(1:8,[1 1 4 2]); tf.phase=tf.power/10;
for method={'standard','dot','dotderiv'}
    s=nf_rmerp(tf,[1 1],method{1},'arithmetic','standard');
    r=nf_rmerp(tf,[1 1],method{1},'arithmetic','robust');
    assert(max(abs(s.power_induced(:)-r.power_induced(:)))<1e-12);
end
tf.scale='log10'; tf.power=400+tf.power/100;
r=nf_rmerp(tf,[1 1],'standard','arithmetic','robust');
assert(all(isfinite(r.power_evoked(:))));
caught=false;
try
    nf_rmerp(tf,[1 1],'standard','arithmetic','standard');
catch err
    caught=strcmp(err.identifier,'nf_rmerp:NonfiniteAnalyticSignal');
end
assert(caught && hnf_arithmetic_enabled());

% ICA reconstruction uses the host cutoff in both modes.
matrix=[1 2 3 4; 2 4 6 8; 0 1 0 1];
assert(isequal(hnf_ica_pinv(matrix,'arithmetic','standard'),pinv(matrix)));
row=single([1e38 1 -1e38]);
a=hnf_ica_center(row,'arithmetic','robust');
b=hnf_ica_center(row,'arithmetic','standard');
assert(abs(double(a(2))-2/3)<1e-6 && isequal(b,row-mean(row,2)));
a=nf_prepdata(row,1,0,0,0,0,'arithmetic','robust');
b=nf_prepdata(row,1,0,0,0,0,'arithmetic','standard');
assert(abs(double(a(2))-2/3)<1e-6 && isequal(b,row-mean(row,2)));

% The compiled prep route projects one multichannel epoch at a time. The
% subsequent analytic signal must run down time separately for every channel.
if hnf_mex_available('hnf_prep_traces_mex')
    traces = nf_prepdata(e.data,1,1,0,0,0,'arithmetic','robust');
    z = nf_prepdata(e.data,1,1,0,1,0,'arithmetic','robust');
    for epoch = 1:size(z,3)
        for channel = 1:size(z,1)
            expected = hilbert(traces(channel,:,epoch));
            assert(max(abs(z(channel,:,epoch)-expected))<1e-12);
        end
    end
end

% Six Cartesian electrodes on a unit sphere, translated far from the origin.
e.nbchan=6; e.data=randn(6,256,2); e.icachansind=1:6; e.icaweights=eye(6);
e.icasphere=eye(6); e.icawinv=eye(6); e.icaact=[];
xyz=[eye(3);-eye(3)];
for k=1:6
    e.chanlocs(k).labels=num2str(k);
    e.chanlocs(k).X=1e8+xyz(k,1);
    e.chanlocs(k).Y=1e8+xyz(k,2);
    e.chanlocs(k).Z=1e8+xyz(k,3);
end
[~,r]=nfADJUST(e,'emitWarnings',false,'arithmetic','robust');
[~,s]=nfADJUST(e,'arithmetic','standard','emitWarnings',false);
assert(norm(r.geometry.mapUnitCoordinates-xyz,'fro')<1e-12);
assert(norm(s.geometry.mapUnitCoordinates-xyz,'fro')>1);
% Octave 9 stores diagonal mixing matrices compactly. Row-standardization
% must agree with an ordinary full matrix that has exactly the same values.
diagonalEEG=e;
diagonalEEG.icaweights=diag(1:6);
diagonalEEG.icawinv=diag(1./(1:6));
denseEEG=diagonalEEG;
denseMap=zeros(6,6); denseMap(1:7:end)=1./(1:6);
denseEEG.icawinv=denseMap;
[di,dc]=nfADJUST(diagonalEEG,'emitWarnings',false,'arithmetic','standard');
[fi,fc]=nfADJUST(denseEEG,'emitWarnings',false,'arithmetic','standard');
assert(isequal(di,fi) && isequaln(dc.features,fc.features));
% The legacy ADJUST zone functions also accept unnormalized maps directly.
locations=struct('theta',{-45,-47,-48,45,120,130},'radius',{.5,.5,.5,.5,.5,.5}, ...
    'X',{1,1,1,1,1,1},'Y',{0,0,0,0,0,0},'Z',{0,0,0,0,0,0});
map=[1e38 1 -1e38 0 0 0];
[~,left]=hnf_compute_SED(map,locations,1,'arithmetic','robust');
[~,left0]=hnf_compute_SED(map,locations,1,'arithmetic','standard');
assert(abs(left-1/3)<1e-15 && left0==mean(map(1:3)));
[~,~,~,front]=hnf_compute_SAD(map,locations,1,'arithmetic','robust');
assert(abs(front-.25)<1e-15);
assert(hnf_compute_GD(realmax*ones(1,6),locations,1,'arithmetic','robust')==0);
assert(abs(hnf_trim_and_mean(map(1:3),'arithmetic','robust')-1/3)<1e-15);
% Changing Cartesian units must preserve adjacency, including a pair of
% antipodes outside the threshold.
for gain=[1e-200 1e200]
    ch=struct('X',{gain 0 -gain},'Y',{0 gain 0},'Z',{0 0 0});
    expected=[1 1 0;1 1 1;0 1 1];
    assert(isequal(hnf_spatial_neighbors(ch,1.5*gain,'arithmetic','robust'),expected));
    raw=hnf_spatial_neighbors(ch,1.5*gain,'arithmetic','standard');
    assert(raw(1,2)==(sqrt(2*gain^2)<=1.5*gain) && raw(1,3)==(sqrt((2*gain)^2)<=1.5*gain));
end
% An antisymmetric ocular map crosses both released Beall feature thresholds.
theta=[-45 45 0 80 -115 115 90*ones(1,10)];
radii=[.55 .55 .55 .4 .4 .4 .3*ones(1,10)];
ch=struct('theta',num2cell(theta),'radius',num2cell(radii), ...
    'X',num2cell(1:16),'Y',num2cell(ones(1,16)),'Z',num2cell(zeros(1,16)));
ocular=[1 -1 zeros(1,14)];
for classifier={@hnf_beall_blink,@hnf_beall_horizontal}
    f=classifier{1};
    assert(isequal(f([],ocular,ch,1,'arithmetic','standard'),1));
    for gain=[1e-190 1e190]
        assert(isequal(f([],gain*ocular,ch,1,'arithmetic','robust'),1));
        raw=f([],gain*ocular,ch,1,'arithmetic','standard');
        nativeScores=zscore(gain*ocular,0,2);
        assert(~isempty(raw) == (abs(nativeScores(1))>2));
    end
end
if exist('OCTAVE_VERSION','builtin')
    % A finite peak width when a direct sum of adjacent heights overflows.
    spectrum=[1.2e308 1.5e308 1.2e308];
    [~,~,w,h]=hnf_mara_peaks(spectrum,1:3,'arithmetic','robust');
    assert(abs(w-1)<1e-14 && h==spectrum(2)-spectrum(1));
    [~,~,ordinary]=hnf_mara_peaks(spectrum,1:3,'arithmetic','standard');
    assert(~isfinite(ordinary));
    tiny=realmin*eps;
    [~,~,w]=hnf_mara_peaks([tiny 2*tiny tiny],1:3,'arithmetic','robust');
    assert(w==1);
end
normal=[-4 -3 -1 0 4 5 5 6];
assert(abs(hnf_EM(normal,'arithmetic','standard')-hnf_EM(normal))<1e-10);

% A custom covariance must pass PSD validation before the following REST check.
try
    nf_preprocess(e,'precleanMethod','gedai','gedaiOptions',struct( ...
      'referenceMatrixType',diag([realmax realmax]),'outputReferenceChannel','REST'), ...
      'arithmetic','robust');
    error('test:ExpectedFailure','Custom-matrix REST should have been rejected.');
catch err
    assert(strcmp(err.identifier,'nf_preprocess:UnsupportedGEDAIReference'));
end
assert(hnf_arithmetic_enabled());
fprintf('PASS preprocessing arithmetic modes, conventional powers, ICA centering/rank and translated montage.\n');
end
