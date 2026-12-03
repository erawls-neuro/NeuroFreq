function tfce = nf_glm_TFCE(dataX, dataY, varargin)
% NF_GLM_TFCE  Spatially corrected ordinary least-squares coefficients on TF
% measurements.
%
% GENERAL
% -------
% Use nf_glm_TFCE(data,design,chanlocs,freqs,times,nperm,par). In numeric
% data the first dimension indexes observations. A unique dimension matching
% design rows can also be moved first. Empty chanlocs selects a regular grid.
% The default is 1,000 serial draws.
% Supply the design exactly as fitted, including a ones column if an
% intercept is needed. Test each column against reduced-model residual
% randomizations. The returned beta, tstat, p_vals and signed z_vals have a
% leading coefficient dimension.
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

function tfce = local_compute(dataX, dataY, chanlocs, faxis, taxis, nperm, par)
% Resolve the positional axes and permutation controls, then dispatch numeric
% arrays or structured TF measurements to the shared GLM fit.
if nargin < 7 || isempty(par)
    par = 0;
end

if nargin < 6 || isempty(nperm)
    nperm = 1000;
end

if nargin < 5 || isempty(taxis)
    taxis = [];
    disp('[nf_glm_TFCE]: no time axis supplied - assuming data have no time dimension.');
end

if nargin < 4 || isempty(faxis)
    faxis = [];
    disp('[nf_glm_TFCE]: no frequency axis supplied - assuming data have no frequency dimension.');
end

if nargin < 3 || isempty(chanlocs)
    chanlocs = [];
    disp('[nf_glm_TFCE]: no channel locations supplied - assuming single-channel data.');
end

if nargin < 2 || isempty(dataX) || isempty(dataY)
    error('nf_glm_TFCE:DataInputRequired',...
        'at least data must be supplied...see help for dimensions and other inputs.');
end

design = hnf_design_predictors(dataY,'glm');
runner = @(x,ch,f,t) local_glm_core_numeric(x,design,ch,f,t,nperm,par);
if isstruct(dataX)
    hnf_stats_check_observations(dataX);
    tfce = hnf_design_tfset(dataX,design,runner,chanlocs,faxis,taxis,'glm');
    disp(['Recommended methods text: GLM with significance testing' ...
      ' with correction for multiple comparisons was conducted using ' ...
      'threshold-free cluster enhancement (TFCE; Mensen & Khatami, 2013) ' ...
      'using functions from the ept-TFCE toolbox (Mensen & Khatami, 2013).']);
else
    tfce = runner(dataX,chanlocs,faxis,taxis);
    disp('[nf_glm_TFCE]: tfce-corrected glm computation complete');
end
end

function r = local_glm_core_numeric(dataX, design, chanlocs, faxis, taxis, nperm, par)
% Fit one numeric mass-univariate GLM. Return coefficients in input units and
% assign score signs from coefficient t statistics after converting spatially
% corrected p-values.

designMat = design.matrix;
nObs = size(designMat, 1);

if size(dataX, 1) ~= nObs
    dataX = hnf_design_obs_first(dataX,nObs,'nf_glm_TFCE');
end

tfc = hnf_ept_TFCE_glm(dataX,designMat,chanlocs, ...
    'parallel',par ~= 0,'nperm',nperm,'flag_ft',isempty(chanlocs));

r = struct();

r.data = dataX;

r.corrvar = design.original;
r.designTab = design.table;

r.fixedNames = design.names;
r.droppedVars = design.dropped;

r.obs = squeeze(mean(dataX, 1));
r.sd = squeeze(std(dataX, 0, 1));

r.beta = tfc.Beta;
r.df = tfc.df;
r.tstat = tfc.Obs;
r.p_vals = tfc.P_Values;

p = r.p_vals;

pmin = 1 ./ (nperm + 1);

if pmin < eps %#ok
    pmin = eps;
end

pmax = 1;

p = max(p, pmin);
p = min(p, pmax);

sgn = sign(r.tstat);

r.z_vals = sgn .* hnf_stats_zfromp(p);

r = hnf_design_axes(r,'glm',chanlocs,faxis,taxis);
end
