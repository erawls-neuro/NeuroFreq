function PAC = nf_mipac_cross(phas, pow, varargin)
% NF_MIPAC_CROSS    Cross-channel MI-based PAC (phase from phaseCh, amplitude from ampCh).
%
%   phas    : [nChan_phase_total x nLoF x nTimes x nTrial]
%   pow     : [nChan_amp_total   x nHiF x nTimes x nTrial]
%   nperm   : number of time-shift surrogates (0 = raw MI)
%   nbin    : phase bin count (default: 18)
%   phaseCh : vector of indices into phas channels (default: all)
%   ampCh   : vector of indices into pow channels  (default: all)
%   use_mex : logical, use MI MEX and timeshift MEX if available
%
%   Output:
%   PAC : [nPhaseChan x nAmpChan x nLoF x nHiF x nTrial]
%         If nperm == 0  -> raw MI
%         If nperm  > 0  -> z-scored MI
%
% For each selected channel pair and trial, group weights by low-frequency
% phase (radians) over time. Empty bins leave MI undefined. Reordered or
% repeated channel indices are kept on separate output axes.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,5); %#ok<NASGU>
[nperm, nbin, phaseCh, ampCh, use_mex] = args{:};
if inputCount < 3 || isempty(nperm)
    nperm = 0;
end

if inputCount < 4 || isempty(nbin)
    nbin = 18;
end

if inputCount < 7 || isempty(use_mex)
    use_mex = true;
end

validateattributes(nperm, {'numeric'}, {'real','scalar','finite','integer','nonnegative'});
validateattributes(nbin, {'numeric'}, {'real','scalar','finite','integer','>=',2});
validateattributes(use_mex, {'numeric','logical'}, {'real','scalar','binary'});

PAC = hnf_pac_trial_scores(phas,pow,phaseCh,ampCh,nperm,'mi',nbin,use_mex,true);
end
