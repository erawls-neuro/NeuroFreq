function tfRes = nf_stransform(data, Fs, varargin)
% NF_STRANSFORM    Calculates time-frequency of an input dataset (1/2/3D) using the Stockwell transform (S-transform).
%
% GENERAL
% -------
% Calculates time-frequency of an input dataset (1/2/3D) using the
% Stockwell transform (S-transform).
%
% S-transform is a middle ground between the CWT and STFT - it windows FFT
% components by frequency-domain Gaussians, and recovers time-domain data
% following windowing via inverse-FFT.
%
% Expected dimensions: channel (1), time samples (2), trials/segments (3;
% optional).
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
% 3) factor: Gaussian windowing factor. Usually 1, 3 for high resolution.
% 4) verbose: print verbose output? 0 or 1, defaults to 0
%
% The complex Stockwell coefficient uses an epoch-start carrier.
% phaseReferenceSeconds records the time-dependent offset for instantaneous
% phase conversion. The frequency grid includes DC and reaches Nyquist only
% for even input length.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,2); %#ok<NASGU>
[factor, verbose] = args{:};
if inputCount < 4 || isempty(verbose)
    verbose = 0;
end
if inputCount < 3 || isempty(factor)
    factor = 1;
    if verbose == 1
        disp('[nf_stransform]: setting factor to 1 (default)');
    end
end
if nargin < 2 || isempty(Fs) || isempty(data)
    error('nf_stransform:InputsRequired',...
        'at least a signal and sampling rate are required inputs');
end
data = hnf_tf_input(data, Fs);
validateattributes(factor, {'numeric'}, {'scalar','real','positive','finite'});
nChan  = size(data, 1);
nTimes = size(data, 2);
if ndims(data) == 3
    nTrls = size(data, 3);
else
    nTrls = 1;
end

% Positive DFT frequencies; odd-length epochs have no Nyquist bin.
fout = (0:floor(nTimes/2))*(Fs/nTimes);

stransPow  = zeros(nChan, numel(fout), nTimes, nTrls);
stransPhas = zeros(nChan, numel(fout), nTimes, nTrls);

if verbose, disp('[nf_stransform]: beginning stockwell transform'); end

for i = 1:nChan
    
    for j = 1:nTrls
        
        dataY = squeeze(data(i, :, j));
        
        % optimized Stockwell S-transform
        tmpTF = stransf_optimized(dataY, factor);
        
        [stransPow(i,:,:,j),stransPhas(i,:,:,j)] = hnf_powphase(tmpTF);
        
    end
    
end

tfRes.power   = hnf_tf_output(stransPow);
tfRes.phase   = hnf_tf_output(stransPhas);
tfRes.freqs   = fout;
tfRes.times   = (0:nTimes-1)/Fs;
tfRes.nsensor = nChan;
tfRes.ntrls   = nTrls;
tfRes.Fs      = Fs;
tfRes.factor  = factor;
tfRes.method  = 'stransform';
% Stockwell phase is referenced to a carrier starting at epoch sample 1.
tfRes.phaseReference = 'epoch-start-carrier';
tfRes.phaseReferenceSeconds = tfRes.times;
tfRes.scale   = 'linear';

if verbose, disp('[nf_stransform]: stockwell transform complete'); end

end



function stockTF = stransf_optimized(data, factor)
%STRANSF_OPTIMIZED  Stockwell S-transform (optimized Stockwell 1996 code)
%
%   stockTF = stransf_optimized(data, factor)
%
%   data   : column or row vector (real or analytic)
%   factor : Gaussian windowing factor (usually 1, 3 for higher resolution)
%
%   stockTF: matrix of size (fix(n/2)+1) x n
%            row 1    : DC (mean)
%            rows 2.. : positive-frequency S-transform slices
%
% Index the shifted spectrum cyclically at each frequency and form one
% inverse FFT per window. The DC row is constant at the arithmetic mean of
% the epoch.
data = data(:).';
n = length(data);
% FFT and wrap to length 2n as in original code
vector_fft = nf_compute('fft',data);
vector_fft = [vector_fft, vector_fft];
% output: (fix(n/2)+1) x n
stockTF = zeros(fix(n / 2) + 1, n);
% DC row: mean across time
stockTF(1, :) = mean(data) * ones(1, n);
% persistent index caches for speed across channels/trials
persistent idx1_cache
persistent idx2_cache
persistent n_cache
if isempty(n_cache) || n_cache ~= n
    idx1_cache = (0:(n - 1)).^2;
    idx2_cache = (-n:-1).^2;
    n_cache    = n;
end
idx1 = idx1_cache;
idx2 = idx2_cache;
% base constant for Gaussian exponent
baseConst = -factor * 2 * pi^2;
halfN = fix(n / 2);
% The native window packer makes one contiguous time column per frequency,
% allowing a batch of independent inverse FFTs. Reuse Gaussian weights for
% equal-length epochs with the same factor, capped at 4 MiB per work block.
if isa(factor,'double') && hnf_mex_available('hnf_stockwell_window_mex')
    persistent cachedWeights cachedFactor
    blockSize = max(1,floor((4*1024^2)/(8*n)));
    if halfN <= blockSize
        if ~isequal(size(cachedWeights),[n halfN]) || ~isequal(cachedFactor,factor)
            scales = baseConst./((1:halfN).^2);
            % This small bank is reused across calls, including CPU-reference
            % runs. Generate its fixed constants with the host arithmetic.
            cachedWeights = exp(idx1(:)*scales) + exp(idx2(:)*scales);
            cachedFactor = factor;
        end
    end
    nativeSucceeded = true;
    for first = 1:blockSize:halfN
        bins = first:min(halfN,first+blockSize-1);
        if halfN <= blockSize
            weights = cachedWeights;
        else
            scales = baseConst./(bins.^2);
            weights = exp(nf_compute('mtimes',idx1(:),scales)) + exp(nf_compute('mtimes',idx2(:),scales));
        end
        try
            block = hnf_stockwell_window_mex(vector_fft,weights,double(first));
        catch err
            if ~hnf_mex_load_error(err), rethrow(err); end
            nativeSucceeded = false;
            break
        end
        stockTF(bins+1,:) = nf_compute('ifft',block,[],1).';
    end
    if nativeSucceeded, return, end
end
for banana = 1:halfN
    % scale for this frequency bin
    scale = baseConst / (banana^2);
    % Gaussian window across time indices
    gauss = exp(scale * idx1) + exp(scale * idx2);
    % frequency-domain slice for this bin
    fftSlice = vector_fft(banana + 1:banana + n);
    % inverse FFT to recover time-domain localized component
    stockTF(banana + 1, :) = nf_compute('ifft',fftSlice .* gauss);
end
end
