function tfce = nf_onesample_TFCE(dataX, varargin)
% NF_ONESAMPLE_TFCE  One-sample t maps for symmetric within-observation contrasts.
%
% Simple permutation tests assume independent, exchangeable observations.
% Pooled repeated trials across participants require a subject-aware design.
% Sign flips require independent differences symmetric about h0.
%
% GENERAL
% -------
% Uses routines from ept-TFCE to run a mass-univariate
% TFCE-corrected set of tests on input data series. Dimensions
% of input dataX MUST be subjects first. The dimensions may otherwise be
% subjectXtime, subjectsXfrequencies, subjectsXchannelsXtimes,
% subjectsXchannelsXfrequencies, or subjectsXchannelsXfrequenciesXtimes.
% The code will determine from the other arguments what the dimensions are.
%
% With a TF structure, run the contrast on each selected measure and
% condition. The null h0 defaults to zero.
%
% INPUTS
% ------
% 1) dataX - a matrix of data for statistical testing (must be subjects X
%   channels X frequencies X time, any dimensions except subject may be
%   missing)
% 2) h0 - null hypothesis value
% 3) chanlocs - channel locations (EEGLAB format; may be missing)
% 4) faxis - frequency axis, may be missing, in Hz
% 5) taxis - time points considered for testing, may be missing
% 6) nperm - number of permutations for cluster testing, default 1,000
% 7) par - parallel draw loop. 0 = no, 1 = yes (default 0)
%
% OUTPUTS
% -------
% 1) tfce - a structure containing results of testing. Can be passed
% on to plotting routines. The p_vals field contains spatially corrected p-values.
%
% 'arithmetic','robust' or 'arithmetic','standard' selects the arithmetic used throughout this call.
[varargin, arithmeticGuard] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
tfce = local_compute(dataX, varargin{:});
end

function tfce = local_compute(dataX,h0,chanlocs,faxis,taxis,nperm,par,varargin)
% Resolve the null contrast and map axes, then apply the one-sample analysis
% to numeric data or to the selected slices of a TF set.
if isstruct(dataX) == 1
    hnf_stats_check_observations(dataX);
    if nargin < 7 || isempty(par) == 1
        par = 0;
    end

    if nargin < 6 || isempty(nperm) == 1
        nperm = 1000;
    end

    if nargin < 5 || isempty(taxis) == 1
        taxis = [];
    end

    if nargin < 4 || isempty(faxis) == 1
        faxis = [];
    end

    if nargin < 3 || isempty(chanlocs) == 1
        chanlocs = [];
    end

    if nargin < 2 || isempty(h0) == 1
        h0 = 0;
    end

    if isempty(chanlocs) == 1
        if isfield(dataX, 'chanlocs') == 1
            chanlocs = dataX.chanlocs;
        end
    end

    if isempty(faxis) == 1
        if isfield(dataX, 'freqs') == 1
            faxis = dataX.freqs;
        end
    end

    if isempty(taxis) == 1
        if isfield(dataX, 'times') == 1
            taxis = dataX.times;
        end
    end

    runner = @(X) nf_onesample_TFCE(X, h0, chanlocs, faxis, taxis, nperm, par);

    tfce = nf_tfstats_apply(dataX, runner, varargin{:});

    tfce.test = 'onesample';
    tfce.h0 = h0;
    tfce.nperm = nperm;
    tfce.par = par;

    return
end

% -----------------------------
% Numeric original behavior
% -----------------------------
if nargin < 7 || isempty(par) == 1
    par = 0;
end

if nargin < 6 || isempty(nperm) == 1
    nperm = 1000;
end

if nargin < 2 || isempty(h0) == 1
    h0 = 0;
    disp('[nf_onesample_TFCE]: no null hypothesis supplied; assuming 0.');
end

if nargin < 5 || isempty(taxis) == 1
    taxis = [];
    disp('[nf_onesample_TFCE]: no time axis supplied - assuming data have no time dimension.');
end

if nargin < 4 || isempty(faxis) == 1
    faxis = [];
    disp('[nf_onesample_TFCE]: no frequency axis supplied - assuming data have no frequency dimension.');
end

if nargin < 3 || isempty(chanlocs) == 1
    chanlocs = [];
    disp('[nf_onesample_TFCE]: no channel locations supplied - assuming single-channel data.');
end

if nargin < 1 || isempty(dataX) == 1
    error('nf_onesample_TFCE:DataRequired',...
        'at least data must be supplied...see help for dimensions and other inputs.');
end

if ~isempty(chanlocs)
    if par == 0
        tfc = hnf_ept_TFCE_onesample(dataX, h0, chanlocs, 'nperm', nperm);
    else
        tfc = hnf_ept_TFCE_onesample_par(dataX, h0, chanlocs, 'nperm', nperm);
    end
else
    if par == 0
        tfc = hnf_ept_TFCE_onesample(dataX, h0, [], 'nperm', nperm, 'flag_ft', 1);
    else
        tfc = hnf_ept_TFCE_onesample_par(dataX, h0, [], 'nperm', nperm, 'flag_ft', 1);
    end
end

tfce = struct();

tfce.power = dataX;
tfce.df = size(dataX, 1) - 1;

if ~isempty(taxis)
    tfce.times = taxis;
end

if ~isempty(faxis)
    tfce.freqs = faxis;
end

if ~isempty(chanlocs)
    tfce.chanlocs = chanlocs;
end

tfce.tstat = tfc.Obs;
tfce.p_vals = tfc.P_Values;
tfce.method = 'tfce';

disp('[nf_onesample_TFCE]: tfce-corrected one-sample t-test computation complete');

end







