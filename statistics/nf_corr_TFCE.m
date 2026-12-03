function tfce = nf_corr_TFCE(dataX, dataY, varargin)
% NF_CORR_TFCE  Spatially corrected Pearson correlations on TF measurements.
%
% GENERAL
% -------
% Use nf_corr_TFCE(data,design,chanlocs,freqs,times,nperm,par). In numeric
% data the first dimension indexes observations. A unique dimension matching
% design rows can also be moved first. Empty chanlocs selects a regular grid.
% The default is 1,000 serial draws.
% The predictor mode (input 8) is 'auto', 'predictors' or 'pointwise'. In
% auto mode, equal multi-column array shapes use matched locations. A table
% always supplies design columns. The result contains corrcoef, tstat and
% corrected p_vals.
%
% For a NeuroFreq structure each power/phase measure is fitted independently.
% Average data produce a result per condition. Trial data produce a single
% result in results.all. Design rows must match observations for each fit.
% Row permutations require exchangeable observations. Model the subject
% explicitly for population inference from repeated trials.
%
% OPTIONS
% -------
% Append 'arithmetic','robust' (default at top level) or
% 'arithmetic','standard'. The former equilibrates measurement and design
% columns. Both use the same randomization design and spatial tail counting.
[varargin, arithmeticGuard] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
tfce = local_compute(dataX, dataY, varargin{:});
end

function tfce = local_compute(dataX, dataY, chanlocs, faxis, taxis, nperm, par, predictorMode)
% Resolve the positional axes, permutation count and predictor mode. Dispatch
% an entire TF set or a numeric observation array to the corresponding
% analysis.
if nargin < 8 || isempty(predictorMode), predictorMode = 'auto'; end
if nargin >= 2 && isa(dataY,'table'), predictorMode = 'predictors'; end
if nargin < 7 || isempty(par)
    par = 0;
end

if nargin < 6 || isempty(nperm)
    nperm = 1000;
end

if nargin < 5 || isempty(taxis)
    taxis = [];
    disp('[nf_corr_TFCE]: no time axis supplied - assuming data have no time dimension.');
end

if nargin < 4 || isempty(faxis)
    faxis = [];
    disp('[nf_corr_TFCE]: no frequency axis supplied - assuming data have no frequency dimension.');
end

if nargin < 3 || isempty(chanlocs)
    chanlocs = [];
    disp('[nf_corr_TFCE]: no channel locations supplied - assuming single-channel data.');
end

if nargin < 2 || isempty(dataX) || isempty(dataY)
    error('nf_corr_TFCE:DataRequired',...
        'at least data must be supplied...see help for dimensions and other inputs.');
end

design = hnf_design_predictors(dataY,'corr');
runner = @(x,ch,f,t) local_corr_core_numeric(x,design,ch,f,t,nperm,par,predictorMode);
if isstruct(dataX)
    hnf_stats_check_observations(dataX);
    tfce = hnf_design_tfset(dataX,design,runner,chanlocs,faxis,taxis,'corr');
else
    tfce = runner(dataX,chanlocs,faxis,taxis);
    disp('[nf_corr_TFCE]: tfce-corrected correlation computation complete');
end
end

function r = local_corr_core_numeric(dataX, design, chanlocs, faxis, taxis, nperm, par, predictorMode)
% Fit a single numeric correlation analysis. Preserve the supplied numeric or
% table design in the result and use the matched observation count for the
% reported r-to-t transformation.

dataYmat = design.matrix;
nObs = size(dataYmat, 1);

if size(dataX, 1) ~= nObs
    dataX = hnf_design_obs_first(dataX, nObs,'nf_corr_TFCE');
end

tfc = hnf_ept_TFCE_corr(dataX,dataYmat,chanlocs, ...
    'parallel',par ~= 0,'nperm',nperm,'flag_ft',isempty(chanlocs),'corr_mode',predictorMode);

obs = tfc.Obs;

r = struct();

r.power = dataX;

r.corrvar = design.original;
r.designTab = design.table;

r.fixedNames = design.names;
r.droppedVars = design.dropped;

r.df = size(dataX, 1) - 2;

r.corrcoef = obs;
r.predictorMode = tfc.predictorMode;
r.tstat = obs .* sqrt(r.df ./ (1 - obs .^ 2));

r.p_vals = tfc.P_Values;
r.method = 'tfce';

r = hnf_design_axes(r,'corr',chanlocs,faxis,taxis);

end
