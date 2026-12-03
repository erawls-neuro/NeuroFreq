function PAC = nf_erpac_cross(phas, pow, varargin)
% NF_ERPAC_CROSS    Cross-channel ERPAC (phase from phaseCh, amplitude from ampCh).
%
%   phas    : [nChan_phase_total x nLoF x nTimes x nTrial]
%   pow     : [nChan_amp_total   x nHiF x nTimes x nTrial]
%   nperm   : number of trial permutations for z-scoring (0 = raw ERPAC)
%   phaseCh : vector of indices into phas channels (default: all)
%   ampCh   : vector of indices into pow channels  (default: all)
%   use_mex : logical, whether to use MEX kernels (default: true)
%
%   Output:
%   PAC : [nPhaseChan x nAmpChan x nLoF x nHiF x nTimes]
%         If nperm == 0  -> raw ERPAC (rho)
%         If nperm  > 0  -> z-scored ERPAC
%
% Angles are radians. Each sample time receives a circular-linear
% correlation over trials. Selections may repeat channel indices. Trial
% permutations share an order across high-frequency and amplitude-channel
% comparisons for a given phase series.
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

[phaseCh,ampCh,nLoF,nHiF,nTimes,nTrial] = hnf_pac_grid(phas,pow,phaseCh,ampCh,false);
nPhaseChan = numel(phaseCh);
nAmpChan = numel(ampCh);

PAC = zeros(nPhaseChan, nAmpChan, nLoF, nHiF, nTimes);

% Precompute amplitude side: flatten all amp channels and hi-freqs
pow_sel = pow(ampCh, :, :, :);
pow_all = nf_compute('permute',pow_sel, [4, 3, 2, 1]);
nVars   = nTimes * nHiF * nAmpChan;
pow_long = reshape(pow_all, [nTrial, nVars]);

for iPhase = 1:nPhaseChan
    chP = phaseCh(iPhase);
    
    for f1 = 1:nLoF
        phase_cf = reshape(phas(chP,f1,:,:), [nTimes,nTrial]);
        phase_cf = phase_cf.';
        phase_rep = repmat(phase_cf, [1, 1, nHiF, nAmpChan]);
        phase_long = reshape(phase_rep, [nTrial, nVars]);
        
        rho_flat = hnf_clcorr_kernel(phase_long, pow_long, use_mex);
        
        out_flat = rho_flat;
        if nperm > 0
            out_flat = hnf_pac_permutation_z(phase_cf, pow_long, rho_flat, ...
                nperm, 'erpac', 0, use_mex, true);
        end
        
        out_3d = reshape(out_flat, [nTimes, nHiF, nAmpChan]);   % [time x hiF x ampChan]
        out_3d = nf_compute('permute',out_3d, [3, 2, 1]);                    % [ampChan x hiF x time]
        PAC(iPhase, :, f1, :, :) = out_3d;
        
    end
end
end
