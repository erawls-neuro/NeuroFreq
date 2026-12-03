function [tfd,t,f] = hnf_type2_distribution(x,fs,nfreq,wlen,inputCount,binomial,varargin)
% HNF_TYPE2_DISTRIBUTION    Sample Cohen's class distribution at signed lags.
% x is a real or complex signal vector. fs is in Hz. nfreq sets the number
% of DFT bins and wlen is an even lag-window length in samples. inputCount
% counts supplied positional arguments on the public entry point, where
% omitted values select fs=1 and nfreq=wlen=2*numel(x).
% Return a real nfreq-by-numel(x) map, time (seconds) and centered frequency
% (Hz). Row one of the unsmoothed autocorrelation corresponds to lag zero.
% Kernel formulas and normalization follow Jeff O'Neill's DiscreteTFDs.
% A direct caller can override inherited 'arithmetic' with 'robust' or
% 'standard'. Public wrappers normally establish the mode once per call.
if ~isempty(varargin)
    [~,~,arithmeticGuard] = hnf_arithmetic_arguments(varargin,6,0); %#ok<NASGU>
end
validateattributes(x, {'numeric'}, {'vector','nonempty','nonsparse'});
x = double(x(:));
N = length(x);
if (inputCount < 4)
  wlen = 2*N;
end
if (inputCount < 3)
  nfreq = 2*N;
end
if (inputCount < 2)
  fs = 1;
end

if (nfreq < wlen)
  error('wlen must be less than or equal to nfreq!');
end
if (wlen > 2*N)
  error('wlen must be less than or equal to twice the length of the signal!');
end
validateattributes(fs, {'numeric'}, {'scalar','real','finite','positive'});
validateattributes(nfreq, {'numeric'}, {'scalar','real','integer','positive'});
validateattributes(wlen, {'numeric'}, {'scalar','real','integer','positive'});
if mod(wlen,2) ~= 0, error('NeuroFreq:RIDLagWindow','Use an even lag window.'); end
w = wlen/2;

% The binomial kernel builds successive normalized Pascal rows. The
% Born-Jordan kernel instead gives every sample at a given lag equal weight.
ker = zeros(w);
if binomial
    ker(1,1) = 1;
    for tau = 2:w
        previous = ker(tau-1,1:tau-1);
        ker(tau,1:tau) = ([0 previous] + [previous 0])/2;
    end
else
    for tau = 1:w
        ker(tau,1:tau) = ones(1,tau)/tau;
    end
end

% make the acf for positive tau
acf = hnf_lacf2(x, w);

% convolve with the kernel
acf2 = nf_compute('fft',acf.', [], 1);
ker = [ker zeros(w,N-w)];
ker2 = nf_compute('fft',ker.', [], 1);
gacf = nf_compute('ifft',acf2.*ker2, [], 1);
gacf = gacf.';

% make the gacf for negative lags
gacf = [gacf ; zeros(nfreq-wlen+1,N) ; conj(flipud(gacf(2:w,:)))];

%compute the tfd
tfd = real(nf_compute('fft',gacf, [], 1));
tfd = hnf_tfdshift(tfd)/nfreq;

t = 1/fs * (0:N-1);
f = (-floor(nfreq/2):ceil(nfreq/2)-1) * (fs/nfreq);

end
