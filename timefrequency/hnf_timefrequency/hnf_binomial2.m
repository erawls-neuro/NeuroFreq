% binomial2 -- Compute samples of the type II binomial distribution.
function [tfd, t, f] = hnf_binomial2(x, varargin)
%
%  Usage
%    [tfd, t, f] = binomial2(x, fs, nfreq, wlen)
%
%  Inputs
%    x     signal vector
%    fs    sampling frequency of x (optional, default is 1 sample/second)
%    nfreq number of samples to compute in frequency (optional, default
%          is twice the length of x)
%    wlen  length of the rectangular lag window on the auto-correlation
%          function, must be less than or equal to nfreq (optional, default
%          is twice the length of x)
%
%  Outputs
%    tfd  matrix containing the binomial distribution of signal x.  If x has
%         length N, then tfd will be nfreq by N. (optional)
%    t    vector of sampling times (optional)
%    f    vector of frequency values (optional)
%
% If no output arguments are specified, then the binomial distribution is 
% displayed as a time-frequency image.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'standard'.

% Copyright (C) -- see DiscreteTFDs/Copyright

% specify defaults
[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,3); %#ok<NASGU>
[fs, nfreq, wlen] = args{:};
validateattributes(x, {'numeric'}, {'vector','nonempty','nonsparse'});
x = double(x(:));
N = length(x);
narginchk(1,Inf);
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

% make the binomial kernel
%%%%%%%%%%%%%%%%%%%%%%%%%%%%
ker = zeros(w);
ker(1,1) = 1;
for tau = 2:w
  temp = ker(tau-1,1:tau-1);
  ker(tau,1:tau) = ([0 temp] + [temp 0])/2;
end

% Do the computations.
%%%%%%%%%%%%%%%%%%%%%%

% make the acf for positive tau
acf = hnf_lacf2(x, w);

% convolve with the kernel
acf2 = fft(acf.', [], 1);
ker = [ker zeros(w,N-w)];
ker2 = fft(ker.', [], 1);
gacf = ifft(acf2.*ker2, [], 1);
gacf = gacf.';

% make the gacf for negative lags
gacf = [gacf ; zeros(nfreq-wlen+1,N) ; conj(flipud(gacf(2:w,:)))];

%compute the tfd
tfd = real(fft(gacf, [], 1));
tfd = hnf_tfdshift(tfd)/nfreq;

t = 1/fs * (0:N-1);
f = (-floor(nfreq/2):ceil(nfreq/2)-1) * (fs/nfreq);

if (nargout == 0)
  imagesc(t, f, tfd); axis xy; xlabel('Time (s)'); ylabel('Frequency (Hz)');
  clear tfd
end

end
