function phase = hnf_phase_at_sample(TF, varargin)
% Express linear transform coefficients as oscillator phase at sample time.
% Pass a phase array [C,F,T,R] (or [F,T,R] for one sensor). If it contains
% a frequency/time subset, supply the matching indices into the original
% TF axes. The original sensor/trial dimensions and storage shape are kept.
%
% Indices address TF.freqs (Hz) and TF.times (seconds). Carrier offsets
% stored by STFT and Stockwell restore phase in radians on [-pi,pi).
% Historical carrier-referenced data need the original reference metadata. A
% Rihaczek phase has a different physical meaning and raises an error.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,3); %#ok<NASGU>
[phase, freqIndices, timeIndices] = args{:};
if inputCount < 2, phase = TF.phase; end
if inputCount < 3, freqIndices = 1:numel(TF.freqs); end
if inputCount < 4, timeIndices = 1:numel(TF.times); end
if isfield(TF,'phaseReference')
    reference = TF.phaseReference;
elseif isfield(TF,'method') && any(strcmpi(TF.method,{'stransform','stft','RID-Rihaczek'}))
    error('NeuroFreq:PhaseProvenance', ...
        'This historical %s output lacks phase-reference information. Recompute the transform.',TF.method);
else
    return % Ordinary analytic phase in an older or user-created TF structure.
end
switch reference
    case 'instantaneous'
        return
    case 'rihaczek'
        error('NeuroFreq:BilinearPhase','Rihaczek distribution phase is not a linear oscillator phase.');
    case 'epoch-start-carrier'
        offset = TF.phaseReferenceSeconds;
        if numel(offset) ~= numel(TF.times)
            error('NeuroFreq:PhaseGrid','Stockwell phase offsets must match the time grid.');
        end
        offset = reshape(offset(timeIndices),1,[]);
    case 'frame-start-carrier'
        offset = TF.phaseReferenceSeconds;
        validateattributes(offset,{'numeric'},{'real','finite','scalar'});
    otherwise
        error('NeuroFreq:PhaseReference','Unknown phase reference "%s".',reference);
end
nf = numel(freqIndices);
nt = numel(timeIndices);
if isfield(TF,'ntrls') && isscalar(TF.ntrls)
    nObs = TF.ntrls;
elseif size(phase,2) == nf && size(phase,3) == nt
    nObs = size(phase,4);
else
    nObs = size(phase,3); % one sensor, sensor dimension omitted
end
nChan = numel(phase)/(nf*nt*nObs);
if ~isfinite(nChan) || nChan ~= fix(nChan) || nChan < 1
    error('NeuroFreq:PhaseDimensions','Phase size disagrees with the selected axes and trial count.');
end
originalSize = size(phase);
phase = reshape(phase,nChan,nf,nt,nObs);
cycles = nf_compute('mtimes',reshape(TF.freqs(freqIndices),[],1),offset);
if hnf_arithmetic_enabled(), cycles = mod(cycles,1); end
advance = reshape(2*pi*cycles,1,nf,[]);
phase = reshape(mod(bsxfun(@plus,phase,advance)+pi,2*pi)-pi,originalSize);
end
