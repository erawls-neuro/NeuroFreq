function [tfRes, p] = nf_tftransform(EEG, varargin)
% NF_TFTRANSFORM    Quickly and flexibly return time-frequency transformations for input EEG data.
%
% GENERAL
% -------
% The main TF transformation function of NeuroFreq. Quickly and flexibly
% return time-frequency transformations for input EEG data. Inputs must be
% EEGLAB .set structures; for raw data matrices use the transform directly
% rather than nf_tftransform. Uses various methods, see the readme in the
% transforms directory for details.
%
% OUTPUT:
% -------
% 1) TF - a structure with information about the TF analysis, including
%   a) times - time grid in seconds
%   b) chanlocs - information about included channels
%   c) freqs - vector of frequencies
%   d) power - TF power
%   e) phase - TF phase
%   f) event and epoch - EEGLAB event metadata, when provided
%   g) behavior - EEG set of trial-by-trial behaviors (if present)
%
% INPUT:
% ------
% 1) EEG - an eeglab structure, required
% For wavelet/dcwt, pass 'ExecutionEnvironment','gpu' to process EEG.data
% in GPU FFT batches. With accelerators enabled, 'auto' follows input residency.
%
% EEG.times is in milliseconds. TF.times is in seconds, including the epoch
% offset. TF.freqs is in Hz. The result preserves method-specific phase
% references. The optional second output is the populated inputParser object.
% Its Results property contains the parsed options. CPU-only configuration
% and an explicit local CPU setting apply to routed operations.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

% parse input
[varargin, arithmeticGuard] = hnf_arithmetic_scope(varargin); %#ok<NASGU>
p = inputParser;
validNumVector = @(x) isnumeric(x) && isreal(x) && isvector(x) && all(isfinite(x));
validMonotonicVector = @(x) isempty(x) || (validNumVector(x) && ...
    all(x >= 0) && all(diff(x) >= 0));
validScalar = @(x) isscalar(x);

%set legal methods
expectedMethods = {'wavelet','stft' ...
                   'filterhilbert' ...
                   'demodulation' ...
                   'dcwt' ...
                   'cwt' ...
                   'stransform' ...
                   'ridbinomial', ...
                   'ridbornjordan', ...
                   'ridrihaczek'};

%DEFAULTS
defaultMethod = 'dcwt';
defaultFreqs = [];
defaultTimes = [EEG.xmin EEG.xmax];
defaultCycles = [];
defaultBandWidth = [];
defaultOrder = [];
defaultWindow = [];
defaultOverlap = [];
defaultlowpassF = [];
defaultMaxLag = [];
defaultCWKernel = [];
defaultfRes = [];
defaultMakePos = [];
defaultVerbose = [];

%INPUTS
addRequired(p, 'EEG');
% The Morlet path supports device-resident FFT batches. Other methods can
% explicitly select CPU when the input data are already on a device.
addParameter(p, 'ExecutionEnvironment', 'auto', @(x) any(strcmpi(x,{'auto','cpu','gpu'})));
addParameter(p, 'method', defaultMethod, @(x) any(strcmpi(x, expectedMethods)));
addParameter(p, 'freqs', defaultFreqs, validMonotonicVector);
addParameter(p, 'times', defaultTimes, @(x) validNumVector(x) && all(diff(x) >= 0));
addParameter(p, 'window', defaultWindow, validScalar);
addParameter(p, 'overlap', defaultOverlap, validScalar);
addParameter(p, 'fBandwidth', defaultBandWidth);
addParameter(p, 'order', defaultOrder, validScalar);
addParameter(p, 'lowpassF', defaultlowpassF, validScalar);
addParameter(p, 'cycles', defaultCycles);
addParameter(p, 'factor', [], validScalar);
addParameter(p, 'fRes', defaultfRes, validScalar);
addParameter(p, 'maxLags', defaultMaxLag);
addParameter(p, 'cwkernel', defaultCWKernel);
addParameter(p, 'makePos', defaultMakePos, validScalar);
addParameter(p, 'verbose', defaultVerbose, validScalar)

%parse
parse(p, EEG, varargin{:});

%get all inputs for ease
method = p.Results.method;
freqs = p.Results.freqs;
window = p.Results.window;
overlap = p.Results.overlap;
fBandwidth = p.Results.fBandwidth;
order = p.Results.order;
lowpassF = p.Results.lowpassF;
cycles = p.Results.cycles;
fRes = p.Results.fRes;
maxLags = p.Results.maxLags;
cwkernel = p.Results.cwkernel;
makePos = p.Results.makePos;
reqT = p.Results.times;
verbose = p.Results.verbose;
Fs = EEG.srate;
data = EEG.data;
if size(data,1) ~= EEG.nbchan || size(data,2) ~= numel(EEG.times)
    error('nf_tftransform:Dimensions','EEG data must be sensors x time x trials, with matching metadata.');
end
times = EEG.times / 1000;

% GREETINGS 
if verbose, disp(['[nf_tftransform]: beginning time-frequency transformation using ' char(method)]); end

% OPTIONS
method = lower(method);
environment = p.Results.ExecutionEnvironment;
if strcmpi(environment,'cpu')
    cpuGuard = nf_compute('cpuScope'); %#ok<NASGU>
end
if ~any(strcmp(method,{'wavelet','dcwt'}))
    if strcmpi(environment,'gpu') && nf_compute('enabled')
        error('nf_tftransform:UnsupportedGPU', ...
            'Explicit MATLAB GPU execution is available for the wavelet/dcwt method.');
    elseif isa(data,'gpuArray') && (strcmpi(environment,'cpu') || ~nf_compute('enabled'))
        data = gather(data);
    end
end
switch method
    case 'stft'
        tfRes = nf_stft(data, Fs, ...
                window, ...
                overlap, ...
                fRes, ...
                verbose);
        times = times(1) + tfRes.times;
    case 'filterhilbert'
        tfRes = nf_filterhilbert(data, Fs, ...
                freqs, ...
                fBandwidth, ...
                order, ...
                verbose);
    case 'demodulation'
        tfRes = nf_demodulation(data, Fs, ...
                freqs, ...
                lowpassF, ...
                order, ...
                verbose);
    case {'dcwt', 'wavelet'}
        tfRes = nf_dcwt(data, Fs, ...
                freqs, ...
                cycles, ...
                verbose,environment);
    case 'cwt'
        tfRes = nf_cwt(data, Fs, verbose);
    case 'stransform'
        tfRes = nf_stransform(data, Fs, p.Results.factor, verbose);
    case 'ridbinomial'
        tfRes = nf_ridbinomial(data, Fs, ...
                fRes, ...
                maxLags, ...
                makePos, ...
                verbose);
    case 'ridbornjordan'
        tfRes = nf_ridbornjordan(data, Fs, ...
                fRes, ...
                maxLags, ...
                makePos, ...
                verbose);
    case 'ridrihaczek'
        tfRes = nf_ridrihaczek(data, Fs, ...
                fRes, ...
                cwkernel, ...
                makePos, ...
                verbose);
end
%END OPTIONS
tfRes.times = times;

%trim freqs & times
if isempty(freqs)
    freqs = tfRes.freqs;
end
fIndices = find(tfRes.freqs >= freqs(1) & tfRes.freqs <= freqs(end));
tIndices = find(tfRes.times >= reqT(1) & tfRes.times <= reqT(end));

if isempty(tIndices) || isempty(fIndices)
    error('nf_tftransform:EmptySelection','No time/frequency bins fall in the requested range.');
end

if EEG.nbchan > 1
    tfRes.power = tfRes.power(:, fIndices, tIndices, :);
    if isfield(tfRes, 'phase')
        tfRes.phase = tfRes.phase(:, fIndices, tIndices, :);
    end
else
    tfRes.power = tfRes.power(fIndices, tIndices, :);
    if isfield(tfRes, 'phase')
        tfRes.phase = tfRes.phase(fIndices, tIndices, :);
    end
end
tfRes.freqs = tfRes.freqs(fIndices);
tfRes.times = tfRes.times(tIndices);
if isfield(tfRes,'phaseReference') && strcmp(tfRes.phaseReference,'epoch-start-carrier')
    tfRes.phaseReferenceSeconds = tfRes.phaseReferenceSeconds(tIndices);
end
% Sampling frequency and timestamps describe the output grid. Preserve the
% input sampling grid as well when the STFT uses a stride greater than one.
tfRes.inputFs = Fs;

%get channel info
tfRes.chanlocs = EEG.chanlocs;

%get events
if isfield(EEG,'event') && ~isempty(EEG.event)
    tfRes.event = EEG.event;
end
if isfield(EEG,'epoch') && ~isempty(EEG.epoch)
    tfRes.epoch = EEG.epoch;
end
if isfield(tfRes,'event') || isfield(tfRes,'epoch')
    % EEGLAB latencies count input samples across epochs. Cropping or
    % striding changes both the sample index and the length of every epoch.
    tfRes = hnf_event_grid(tfRes,EEG.times/1000,tfRes.times,1:size(data,3),[]);
end
if isfield(EEG, 'etc') && isfield(EEG.etc, 'behavior')
    tfRes.behavior = EEG.etc.behavior;
end

% Compatibility fields required by downstream NF functions
if ~isfield(tfRes, 'nsensor')
    tfRes.nsensor = EEG.nbchan;
end

if ~isfield(tfRes, 'ntrls')
    tfRes.ntrls = size(data,3);
end

if ~isfield(tfRes, 'Fs')
    tfRes.Fs = Fs;
end

if ~isfield(tfRes, 'scale') || isempty(tfRes.scale)
    tfRes.scale = 'linear';
end

if verbose, disp(['[nf_tftransform]: time-frequency transformation using ' char(method) ' complete']); end

end
