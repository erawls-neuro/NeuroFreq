function tfRes = nf_demodulation(data, Fs, varargin)
% NF_DEMODULATION    Calculates time-frequency of an input dataset (1/2/3D) using complex demodulation.
%
% GENERAL
% -------
% Calculates time-frequency of an input dataset (1/2/3D) using complex
% demodulation.
%
% Expected dimensions: channel (1), time samples (2), trials/segments (3;
% optional).
%
% Multiplies data with a carrier frequency at frequencies
% 'freqs', then low-pass filters the signal with Butterworth filter
% cutoff lowpassF (Hz) and order 'order'.
%
% OUTPUT
% ------
% tfRes.power uses sensor x frequency x time x trial order. NF omits the
% sensor axis when there is only one sensor. freqs is in Hz, times is in
% seconds from the start of the record, and Fs is the output time-grid rate.
% nsensor and ntrls retain channel and trial counts.
% phase has the same axes as power and is in radians. See phaseReference
% for the convention used by this transform.
%
% INPUT
% -----
% 1) data: 1D(time), 2D(channelXtime) or 3D(channel x time x trial) (REQUIRED)
% 2) Fs: sampling rate of signal, in Hz (REQUIRED)
% 3) freqs: requested frequencies in Hz, defaults to 1:1:Fs/2
% 4) lowpassF: frequency of low-pass Butterworth filter (controls spread),
%   defaults to 2 Hz
% 5) order: order of butterworth filter, defaults to 3
% 6) verbose: print verbose output? 0 or 1, defaults to 0
%
% Shift each requested frequency to baseband, apply a two-pass low-pass
% filter to each trace, and restore the carrier before taking phase. Output
% times are seconds from epoch start and phase is in radians.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,4); %#ok<NASGU>
[freqs, lowpassF, order, verbose] = args{:};
narginchk(2,Inf);
data = hnf_tf_input(data, Fs);
if inputCount < 3 || isempty(freqs), freqs = 1:floor(Fs/2); end
if inputCount < 4 || isempty(lowpassF), lowpassF = 2; end
if inputCount < 5 || isempty(order), order = 3; end
if inputCount < 6 || isempty(verbose), verbose = 0; end
validateattributes(freqs, {'numeric'}, {'real','vector','nonempty','finite','nonnegative','<=',Fs/2});
validateattributes(lowpassF, {'numeric'}, {'real','scalar','positive','finite','<',Fs/2});
validateattributes(order, {'numeric'}, {'real','scalar','integer','positive','finite'});
[nChan,nTimes,nTrls] = size(data);
times = (0:nTimes-1)/Fs;
freqs = freqs(:).';
[z,p,gain] = butter(order,lowpassF/(Fs/2),'low');
[sos,gain] = zp2sos(z,p,gain);
% Each column is one continuous trace. Filter in time, independently for
% every sensor/epoch, so the first sample cannot depend on the prior trial.
traces = reshape(nf_compute('permute',double(data),[2 1 3]),nTimes,[]);
power = zeros(nChan,numel(freqs),nTimes,nTrls);
phase = power;
for k = 1:numel(freqs)
    carrier = exp(-2i*pi*freqs(k)*times.');
    baseband = hnf_zero_phase(sos,gain,3*numel(p),bsxfun(@times,traces,carrier));
    dem = bsxfun(@times, baseband, conj(carrier));
    dem = nf_compute('permute',reshape(dem,nTimes,nChan,nTrls),[2 4 1 3]);
    [power(:,k,:,:),phase(:,k,:,:)] = hnf_powphase(dem);
end
tfRes.power = hnf_tf_output(power);
tfRes.phase = hnf_tf_output(phase);
tfRes.freqs = freqs;
tfRes.times = times;
tfRes.nsensor = nChan;
tfRes.ntrls = nTrls;
tfRes.Fs = Fs;
tfRes.lowpassF = lowpassF;
tfRes.order = order;
tfRes.method = 'demodulation';
tfRes.phaseReference = 'instantaneous';
tfRes.phaseReferenceSeconds = 0;
tfRes.scale = 'linear';
if verbose, disp('[nf_demodulation]: complex demodulation complete'); end
end
