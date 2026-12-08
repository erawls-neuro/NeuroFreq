function PAC = nf_mipac_within(phas, pow, varargin)
% NF_MIPAC_WITHIN    Phase-amplitude coupling via Tort Modulation Index (MI)
%
% GENERAL
% -------
% Averages phase-amplitude coupling using the Tort 2008 modulation index,
% optionally z-scored via permutation.
%
% MI is computed over time samples for each channel × low-freq ×
% high-freq × trial combination.
%
% USAGE
% -----
%   PAC = nf_mipac(phas, pow)
%   PAC = nf_mipac(phas, pow, nperm)
%   PAC = nf_mipac(phas, pow, nperm, nbin)
%   PAC = nf_mipac(phas, pow, nperm, nbin, use_mex)
%
% OUTPUT:
%   PAC  - MI or zMI values, size:
%          channels x loFreqs x hiFreqs x trials
%
% INPUTS:
%   phas    - phase matrix, size:
%             channels x loFreqs x times x trials  (radians, real)
%   pow     - power matrix, size:
%             channels x hiFreqs x times x trials (real)
%   nperm   - number of permutations for z-calculation
%             if 0 or omitted, returns raw MI
%   nbin    - number of phase bins (default 18)
%   use_mex - optional logical (default = true)
%             Controls usage of MI and time-shift MEX kernels.
%
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'standard'.

% Basic checks and defaults
[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,3); %#ok<NASGU>
[nperm, nbin, use_mex] = args{:};
if nargin < 2 || isempty(phas) || isempty(pow)
    error('nf_mipac_within: at least phase and power matrices are required as input');
end
if inputCount < 3 || isempty(nperm)
    nperm = 0;
    disp('nf_mipac_within: nperm = 0, returning raw MI (no permutation z-scoring)');
end
if inputCount < 4 || isempty(nbin)
    nbin = 18;
    disp('nf_mipac_within: using 18 phase bins (default)');
end
if inputCount < 5 || isempty(use_mex)
    use_mex = true;
end

if ~isscalar(nperm) || ~isreal(nperm) || ~isfinite(nperm) || nperm < 0 || nperm ~= round(nperm)
    error('nf_mipac_within: nperm must be a non-negative integer scalar');
end
if ~isscalar(nbin) || ~isreal(nbin) || ~isfinite(nbin) || nbin < 2 || nbin ~= round(nbin)
    error('nf_mipac_within: nbin must be an integer >= 2 scalar');
end
if ~isscalar(use_mex) || (~islogical(use_mex) && ~ismember(use_mex, [0 1]))
    error('nf_mipac_within: use_mex must be a logical scalar');
end
if isempty(phas) || ndims(phas) > 4 || ~isreal(phas)
    error('nf_mipac_within: phas must be real-valued angles in radians');
end
if isempty(pow) || ndims(pow) > 4 || ~isreal(pow)
    error('nf_mipac_within: pow must be real-valued');
end

% Dimension checks
nChan1  = size(phas, 1);
nChan2  = size(pow, 1);
loF     = size(phas, 2);
hiF     = size(pow, 2);
nTimes1 = size(phas, 3);
nTimes2 = size(pow, 3);
nTrial1 = size(phas, 4);
nTrial2 = size(pow, 4);

if nChan1 ~= nChan2 || nTimes1 ~= nTimes2 || nTrial1 ~= nTrial2
    error('nf_mipac_within: dimension mismatch - channels/times/trials must match for phase and power');
end

% checks done - you passed!

nChan  = nChan1;
nTimes = nTimes1;
nTrial = nTrial1;

% Preallocate output: chan x loF x hiF x trial
PAC = zeros(nChan, loF, hiF, nTrial);

% Progress bar
prog = 0;
fprintf(1, 'MI progress: %3d%%', prog);

% Main computation
for f1 = 1:loF
    
    % Phase for this low frequency: [chan x 1 x time x trial]
    phase_lo = phas(:, f1, :, :);
    
    % Reshape to [time x chan x trial] for MI kernel
    phase_tmp     = permute(phase_lo, [3, 1, 4, 2]);
    phase_samples = reshape(phase_tmp, [nTimes, nChan, nTrial]);
    
    for f2 = 1:hiF
        
        % Power for this high frequency: [chan x 1 x time x trial]
        power_hi = pow(:, f2, :, :);
        
        % [time x chan x trial]
        power_tmp     = permute(power_hi, [3, 1, 4, 2]);
        power_samples = reshape(power_tmp, [nTimes, nChan, nTrial]);
        
        % Observed MI using MEX-aware kernel
        mi_3d = hnf_mi_kernel(phase_samples, power_samples, nbin, use_mex);   % [1 x nChan x nTrial]
        obsMI = reshape(mi_3d, [nChan, nTrial]);                          % [nChan x nTrial]
        
        if nperm > 0
            obsMI = hnf_pac_permutation_z(phase_samples, power_samples, obsMI, ...
                nperm, 'mi', nbin, use_mex, false);
        end
        PAC(:, f1, f2, :) = reshape(obsMI, [nChan, 1, 1, nTrial]);
    end
    
    % Update progress bar
    prog = 100 * (f1 / loF);
    fprintf(1, '\b\b\b\b%3.0f%%', prog);
    
end

fprintf(1, '\n');

end
