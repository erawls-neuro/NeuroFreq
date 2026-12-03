function [tfd, t, f] = hnf_born_jordan2(x, varargin)
% HNF_BORN_JORDAN2    Sample the type II Born-Jordan distribution at signed frequencies.
%
%  Usage
%    [tfd, t, f] = hnf_born_jordan2(x, fs, nfreq, wlen)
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
%    tfd  matrix containing the Born_Jordan distribution of signal x.  If x has
%         length N, then tfd will be nfreq by N. (optional)
%    t    vector of sampling times (optional)
%    f    vector of frequency values (optional)
%
% If no output arguments are specified, then the Born_Jordan distribution is 
% displayed as a time-frequency image.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

% Copyright (C) -- see DiscreteTFDs/Copyright

% specify defaults
[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,3); %#ok<NASGU>
[fs, nfreq, wlen] = args{:};
[tfd,t,f] = hnf_type2_distribution(x,fs,nfreq,wlen,inputCount,false);

if (nargout == 0)
  imagesc(t, f, tfd); axis xy; xlabel('Time (s)'); ylabel('Frequency (Hz)');
  clear tfd
end


end
