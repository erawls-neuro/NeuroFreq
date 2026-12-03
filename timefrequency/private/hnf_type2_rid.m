function tfRes = hnf_type2_rid(data, Fs, fRes, maxlags, makePos, method,varargin)
% HNF_TYPE2_RID    Evaluate a type II distribution on NF's positive grid.
% Each sensor and epoch is processed independently. DATA has axes sensor,
% time and trial, Fs is in Hz, and maxlags is supplied in seconds. Empty
% fRes or maxlags selects the transform's native grid or full lag support.
% The binomial kernel historically caps its lag span at the positive bin
% count, whereas Born-Jordan permits the full FFT length. Keep that choice
% when folding signed-frequency rows into the exported linear-energy map.
% A direct caller can override inherited 'arithmetic' with 'robust' or
% 'standard'. Public wrappers normally establish the mode once per call.
if ~isempty(varargin)
    [~,~,arithmeticGuard] = hnf_arithmetic_arguments(varargin,6,0); %#ok<NASGU>
end
data = hnf_tf_input(data,Fs);
[nChan,nTimes,nTrls] = size(data);
[nfft,freqs] = hnf_rid_grid(nTimes,Fs,fRes);
if isempty(maxlags)
    maxlags = 2*nTimes;
else
    validateattributes(maxlags, {'numeric'}, {'real','finite','scalar','positive'});
    maxlags = round(maxlags*Fs);
end
% Type II kernels use an even window and at most N positive lags.
if strcmp(method,'binomial2')
    lagLimit = max(2,numel(freqs));
    distribution = @hnf_binomial2;
else
    lagLimit = nfft;
    distribution = @hnf_born_jordan2;
end
maxlags = 2*floor(min([lagLimit,maxlags,2*nTimes])/2);
if maxlags < 2
    error('NeuroFreq:RIDLagWindow','The effective lag window must contain at least two samples.');
end
power = zeros(nChan,numel(freqs),nTimes,nTrls);
for sensor = 1:nChan
    for trial = 1:nTrls
        signed = distribution(data(sensor,:,trial),Fs,nfft,maxlags);
        % Native DFT order puts DC in row 1, and, for even lengths, the
        % unique Nyquist coefficient in row nfft/2+1.
        native = ifftshift(signed,1);
        power(sensor,:,:,trial) = native(1:numel(freqs),:);
    end
end
if makePos, power = hnf_positive_floor(power); end
tfRes.power = hnf_tf_output(power);
tfRes.freqs = freqs;
tfRes.times = (0:nTimes-1)/Fs;
tfRes.nsensor = nChan;
tfRes.ntrls = nTrls;
tfRes.Fs = Fs;
tfRes.kernel = maxlags;
tfRes.makePos = makePos;
tfRes.method = method;
tfRes.scale = 'linear';
end
