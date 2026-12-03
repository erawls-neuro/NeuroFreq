function PAC = nf_mvlpac_cross(phas, pow, varargin)
% NF_MVLPAC_CROSS    Cross-channel MVL-based PAC (phase from phaseCh, amplitude from ampCh).
%
%   phas    : [nChan_phase_total x nLoF x nTimes x nTrial]
%   pow     : [nChan_amp_total   x nHiF x nTimes x nTrial]
%   nperm   : number of time-shift surrogates (0 = raw MVL)
%   phaseCh : vector of indices into phas channels (default: all)
%   ampCh   : vector of indices into pow channels  (default: all)
%   use_mex : logical, use MVL MEX and timeshift MEX if available
%
%   Output:
%   PAC : [nPhaseChan x nAmpChan x nLoF x nHiF x nTrial]
%         If nperm == 0  -> raw MVL
%         If nperm  > 0  -> z-scored MVL
%
% For each selected pair, average weighted unit phasors over time separately
% per trial. Raw MVL has the units of the weights. Reordered and repeated
% channel indices retain their positions.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,4); %#ok<NASGU>
[nperm, phaseCh, ampCh, use_mex] = args{:};
if inputCount < 3 || isempty(nperm)
    nperm = 0;
end

if inputCount < 6 || isempty(use_mex)
    use_mex = true;
end

validateattributes(nperm, {'numeric'}, {'real','scalar','finite','integer','nonnegative'});
validateattributes(use_mex, {'numeric','logical'}, {'real','scalar','binary'});

PAC = hnf_pac_trial_scores(phas,pow,phaseCh,ampCh,nperm,'mvl',0,use_mex,true);
end
