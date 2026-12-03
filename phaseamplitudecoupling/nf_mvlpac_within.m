function PAC = nf_mvlpac_within(phas, pow, varargin)
% NF_MVLPAC_WITHIN    Phase-amplitude coupling via Mean Vector Length (MVL)
%
% GENERAL
% -------
% Averages phase-amplitude coupling using the MVL measure (Canolty 2006),
% with optional z-scoring via permutation as in Cohen 2014.
% MVL is computed over time samples for each channel × low-freq ×
% high-freq × trial combination.
%
% USAGE
% -----
%   PAC = nf_mvlpac_within(phas, pow)
%   PAC = nf_mvlpac_within(phas, pow, nperm)
%   PAC = nf_mvlpac_within(phas, pow, nperm, use_mex)
%
% OUTPUT:
%   PAC  - MVL or zMVL values with size:
%          channels x loFreqs x hiFreqs x trials
%
% INPUTS:
%   phas    - phase matrix, size:
%             channels x loFreqs x times x trials  (radians, real)
%   pow     - power matrix, size:
%             channels x hiFreqs x times x trials (real)
%   nperm   - number of permutations for z-calculation
%             if 0 or omitted, returns raw MVL
%   use_mex - optional logical (default = true)
%             Controls usage of MVL and time-shift MEX kernels.
%
% Rows of the time-domain estimator correspond to time samples. The raw MVL
% has the units of the high-frequency weights. Permutation scores are
% dimensionless.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

% checks on inputs
[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,2); %#ok<NASGU>
[nperm, use_mex] = args{:};
if nargin < 2 || isempty(phas) || isempty(pow)
    error('nf_mvlpac_within: at least phase and power matrices are required as input');
end
if inputCount < 3 || isempty(nperm)
    nperm = 0;
    disp('nf_mvlpac_within: nperm = 0, returning raw MVL (no permutation z-scoring)');
end
if inputCount < 4 || isempty(use_mex)
    use_mex = true;
end

if ~isscalar(nperm) || ~isreal(nperm) || ~isfinite(nperm) || nperm < 0 || nperm ~= round(nperm)
    error('nf_mvlpac_within: nperm must be a non-negative integer scalar');
end
if ~isscalar(use_mex) || (~islogical(use_mex) && ~ismember(use_mex, [0 1]))
    error('nf_mvlpac_within: use_mex must be a logical scalar');
end
PAC = hnf_pac_trial_scores(phas,pow,[],[],nperm,'mvl',0,use_mex,false);
end
