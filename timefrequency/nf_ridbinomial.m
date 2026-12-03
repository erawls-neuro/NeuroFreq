function tfRes = nf_ridbinomial(data, Fs, varargin)
% NF_RIDBINOMIAL    Calculates time-frequency of an input dataset (1/2/3D) using Cohen's class RID with binomial kernel.
%
% GENERAL
% -------
% Calculates time-frequency of an input dataset (1/2/3D) using Cohen's
% class RID with binomial kernel, adapted from Jeff O'Neill's DiscreteTFDs.
%
% Expected dimensions: channel (1), time samples (2), trials/segments (3;
% optional).
%
% Binomial RID does not provide phase estimates.
%
% OUTPUT
% ------
% tfRes.power uses sensor x frequency x time x trial order. NF omits the
% sensor axis when there is only one sensor. freqs is in Hz, times is in
% seconds from the start of the record, and Fs is the output time-grid rate.
% nsensor and ntrls retain channel and trial counts.
%
% INPUT
% -----
% 1) data: 1D(time), 2D(channelXtime) or 3D(channel x time x trial) (REQUIRED)
% 2) Fs: sampling rate of signal, in Hz (REQUIRED)
% 3) fRes: frequency spacing of output, default grid has n(times) bins
% 4) maxlags: autocorrelation window length in s, capped by the lag and frequency grid
% 5) makePos: make result positive? 0 or 1, defaults to 0
% 6) verbose: print verbose output? 0 or 1, defaults to 0
%
% power contains the real signed distribution on the nonnegative frequency
% bins and the original time grid in seconds. kernel records the even
% lag-window length in samples. With makePos enabled the floor is selected
% independently in each channel and trial.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,4); %#ok<NASGU>
[fRes, maxlags, makePos, verbose] = args{:};
narginchk(2,Inf);
if inputCount < 3, fRes = []; end
if inputCount < 4, maxlags = []; end
if inputCount < 5 || isempty(makePos), makePos = 0; end
if inputCount < 6 || isempty(verbose), verbose = 0; end
tfRes = hnf_type2_rid(data,Fs,fRes,maxlags,makePos,'binomial2');
if verbose, disp('[nf_ridbinomial]: transform complete'); end
end
