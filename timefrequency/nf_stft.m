function tfRes = nf_stft(data, Fs, varargin)
% NF_STFT    Calculates time-frequency of an input dataset (1/2/3D) using short-time Fourier transform.
%
% GENERAL
% -------
% Calculates time-frequency of an input dataset (1/2/3D) using short-time
% Fourier transform with symmetric Hamming windows and a frame-wise FFT.
% If 100% overlap is specified the transform
% will have the same sampling rate as the original data, although it will
% be missing 1/2 the window width from the beginning and the end.
%
% Expected dimensions: channel (1), time samples (2), trials/segments (3;
% optional).
%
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
% 3) window: window width, in s (Hamming), defaults to 0.5
% 4) overlap: overlap of STFTs in percent, defaults to 80%
% 5) fRes: frequency resolution, defaults to 1 Hz
% 6) verbose: print verbose output? 0 or 1, defaults to 0
%
% times locates the midpoint of each complete frame in seconds. window is
% stored in samples and Fs is the frame-rate Fs_input/hop. The DFT phase is
% referenced to the start of each frame. hnf_phase_at_sample converts it to
% the timestamp convention used by PAC.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.


[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,4); %#ok<NASGU>
[window, overlap, fRes, verbose] = args{:};
narginchk(2,Inf);
data = hnf_tf_input(data, Fs);
if inputCount < 3 || isempty(window), window = 0.5; end
if inputCount < 4 || isempty(overlap), overlap = 80; end
if inputCount < 5 || isempty(fRes), fRes = 1; end
if inputCount < 6 || isempty(verbose), verbose = 0; end
validateattributes(window, {'numeric'}, {'real','scalar','finite','positive'});
validateattributes(overlap, {'numeric'}, {'real','scalar','finite','>=',0,'<=',100});
validateattributes(fRes, {'numeric'}, {'real','scalar','finite','positive'});
[nChan,nTimes,nTrls] = size(data);
window = round(window*Fs);
if window < 2 || window > nTimes
    error('nf_stft:WindowLength','The window must contain 2 to %d samples.',nTimes);
end
nfft = round(Fs/fRes);
if nfft < window
    warning('nf_stft:fResTooCoarse','The requested window requires at least %d FFT samples.',window);
    nfft = window;
end
hop = max(1,window-round(window*overlap/100));
starts = 1:hop:nTimes-window+1;
% Symmetric Hamming window, as in hamming(window). Use the explicit frame
% DFT to keep the same scaling and bin order for real and complex signals.
taper = 0.54 - 0.46*cos(2*pi*(0:window-1)/(window-1));
nFreq = floor(nfft/2)+1;
gain = ones(1,nFreq)/sum(taper);
if isreal(data)
    % Peak-amplitude convention for real sinusoids. Only interior bins have
    % a separate negative-frequency partner to combine with the positive one.
    gain(2:end) = 2*gain(2:end);
    if mod(nfft,2) == 0, gain(end) = gain(end)/2; end
end
% Native packing creates contiguous frame columns before applying the FFT.
% Under an eligible device policy the packed batch goes through nf_compute.
% The CPU reference retains the original host FFT of that same batch.
useNative = isa(data,'double') && isa(taper,'double') && isa(gain,'double') && numel(starts)>1 && hnf_mex_available('hnf_stft_mex');
if useNative
    try
        if nf_compute('enabled','fft')
            [power,phase] = hnf_stft_mex(data,taper,double(nfft),double(hop),gain,true);
        else
            [power,phase] = hnf_stft_mex(data,taper,double(nfft),double(hop),gain);
        end
    catch err
        if ~hnf_mex_load_error(err), rethrow(err); end
        useNative = false;
    end
end
if ~useNative
    power = zeros(nChan,nFreq,numel(starts),nTrls);
    phase = power;
    for frame = 1:numel(starts)
        indices = starts(frame)+(0:window-1);
        spectrum = nf_compute('fft',bsxfun(@times, data(:,indices,:), taper), nfft, 2);
        spectrum = bsxfun(@times, spectrum(:,1:nFreq,:), gain);
        [framePower,framePhase] = hnf_powphase(spectrum);
        power(:,:,frame,:) = reshape(framePower,nChan,nFreq,1,nTrls);
        phase(:,:,frame,:) = reshape(framePhase,nChan,nFreq,1,nTrls);
    end
end
tfRes.power = hnf_tf_output(power);
tfRes.phase = hnf_tf_output(phase);
tfRes.freqs = (0:nFreq-1)*Fs/nfft;
% MATLAB spectrogram timestamps each frame half a window from its start.
tfRes.times = (starts-1+window/2)/Fs;
tfRes.nsensor = nChan;
tfRes.ntrls = nTrls;
tfRes.Fs = Fs/hop;
tfRes.window = window;
tfRes.overlap = overlap;
tfRes.method = 'stft';
% A frame DFT is referenced to the beginning of its local window.
tfRes.phaseReference = 'frame-start-carrier';
tfRes.phaseReferenceSeconds = window/(2*Fs);
tfRes.scale = 'linear';
if verbose, disp('[nf_stft]: short time Fourier transform complete'); end
end
