function [phaseCh,ampCh,loF,hiF,nTimes,nTrial] = hnf_pac_grid(phas,pow,phaseCh,ampCh,within)
% HNF_PAC_GRID    Validate coupling axes and resolve channel selections.
% Phase (radians) and power/weights are real arrays on channel x frequency
% x time x trial grids. Singleton time or trial axes can be implicit. The
% two frequency grids may differ. Empty channel lists select all channels
% in input order. Supplied indices retain order and repetitions. Within-
% channel estimators also require both channel counts to match.
if isempty(phas) || ndims(phas)>4 || ~isreal(phas)
    error('NeuroFreq:PACPhase','Expected real phase angles on a channel x frequency x time x trial grid.');
end
if isempty(pow) || ndims(pow)>4 || ~isreal(pow)
    error('NeuroFreq:PACPower','Expected real weights on a channel x frequency x time x trial grid.');
end
[np,loF,nTimes,nTrial] = size(phas);
[na,hiF,weightTimes,weightTrials] = size(pow);
if weightTimes ~= nTimes || weightTrials ~= nTrial || (within && np ~= na)
    error('NeuroFreq:PACGrid','Time and trial counts must match. Within-channel coupling also requires matching channel counts.');
end
if isempty(phaseCh), phaseCh = 1:np; end
if isempty(ampCh), ampCh = 1:na; end
if ~within
    validateattributes(phaseCh,{'numeric'},{'real','vector','integer','positive','<=',np});
    validateattributes(ampCh,{'numeric'},{'real','vector','integer','positive','<=',na});
end
end
