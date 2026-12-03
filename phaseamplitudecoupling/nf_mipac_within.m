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
%   PAC = nf_mipac_within(phas, pow)
%   PAC = nf_mipac_within(phas, pow, nperm)
%   PAC = nf_mipac_within(phas, pow, nperm, nbin)
%   PAC = nf_mipac_within(phas, pow, nperm, nbin, use_mex)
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
% The two inputs share channel, time and trial axes. An empty phase bin
% makes the raw MI undefined for that series. Time-shift surrogates draw
% from the active random stream.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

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
PAC = hnf_pac_trial_scores(phas,pow,[],[],nperm,'mi',nbin,use_mex,false);
end
