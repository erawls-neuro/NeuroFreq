function nf_signal_reference(root,filename,candidate)
% NF_SIGNAL_REFERENCE    Compare two NF revisions using identical synthetic EEG.
%
% For Octave with signal installed, start three isolated processes using
%   OCTAVE=octave-cli tests/validation/compare_signal_reference.sh /path/to/reference /path/to/candidate
% From MATLAB with Signal Processing and Wavelet Toolboxes, run the next
% two calls in SEPARATE fresh sessions with this validation directory on path:
%   nf_signal_reference('/path/to/reference','/tmp/NF_reference.mat')
%   nf_signal_reference('/path/to/candidate','/tmp/NF_candidate.mat')
% In a third session, compare and remove the two temporary MAT files:
%   nf_signal_reference('','/tmp/NF_reference.mat','/tmp/NF_candidate.mat')
%   delete('/tmp/NF_reference.mat','/tmp/NF_candidate.mat')
%
% Use the same interpreter build, packages and CPU/BLAS setup for both runs.
% Each run adds the checkout's scientific source folders, without initializing
% deployment or enabling an external compute profile. No physical GPU is needed.
% An optional NF_PARITY_MEX_PATH names the same ABI-compatible build paths
% (separated by pathsep) for both runs. Without this setting use fresh
% interpreter paths. The shell launcher removes its own temporary files.

if nargin == 3
    original = load(filename,'labels','outputs');
    revised = load(candidate,'labels','outputs');
    assert(isequal(original.labels,revised.labels),'Fixture inventories differ.');
    for k = 1:numel(original.labels)
        assert(same_result(original.outputs{k},revised.outputs{k}), ...
            'Reference differs for %s.',original.labels{k});
    end
    fprintf('Reference parity: all %d named outputs and RNG continuations match.\n',numel(original.labels));
    return
end

oldPath = path;
oldDir = pwd;
oldRng = rng;
restore = onCleanup(@() restore_state(oldPath,oldDir,oldRng)); %#ok<NASGU>
cd(root);
root = pwd;
addpath(root,fullfile(root,'helpers','robustarithmetic'));
for folder = {'timefrequency','phaseamplitudecoupling','spectralparameterization','setutilities'}
    addpath(genpath(fullfile(root,folder{1})));
end
if exist('OCTAVE_VERSION','builtin'), pkg('load','signal'); end
if ~isempty(getenv('NF_PARITY_MEX_PATH')), addpath(getenv('NF_PARITY_MEX_PATH')); end

% Three distinct epochs expose accidental transforms across a trial boundary.
rng(153,'twister');
signals = randn(2,128,3);
times = (0:127)/128;
eeg = struct('data',signals,'srate',128,'times',1000*times,'nbchan',2, ...
    'xmax',times(end),'xmin',0,'chanlocs',[]);
phase = 2*pi*rand(3,2,13,5)-pi;
weights = rand(3,3,13,5);
freqs = 1:16;
spectrum = 2-.7*log10(freqs);
surface = repmat(reshape(spectrum,[1 16 1 1]),[2 1 3 2]);
tf = struct('power',surface,'freqs',freqs,'nsensor',2,'ntrls',2,'scale','log10');
labels = {};
outputs = {};
for choice = {'robust','standard'}
    mode = choice{1};
    args = {'arithmetic',mode};
    for method = {'cwt','wavelet','stft','stransform','demodulation','filterhilbert', ...
            'ridrihaczek','ridbinomial','ridbornjordan'}
        name = method{1};
        tfout = nf_tftransform(eeg,'method',name,'freqs',[8 14],'order',2, ...
            'window',.25,'fRes',4,'maxLags',.25,'verbose',0,args{:});
        record(name,tfout);
    end
    for metric = {'mi','mvl','er'}
        for cross = [false true]
            for nperm = [0 4]
                inputs = {phase,weights,nperm};
                if strcmp(metric{1},'mi'), inputs{end+1} = 5; end
                if cross
                    selection = 'cross';
                    inputs = [inputs,{[3 1 3],[2 1]}]; %#ok<AGROW>
                else
                    selection = 'within';
                end
                name = ['nf_',metric{1},'pac_',selection];
                rng(71,'twister');
                % The interpreted surrogate is part of the reference contract.
                value = feval(name,inputs{:},false,args{:});
                label = sprintf('%s-P%d',name,nperm);
                record(label,value);
                record([label,'-RNG'],rand(3));
            end
        end
    end
    record('tf-spectrum',nf_tfspecparam(tf,'maxPeaks',0,args{:}));
    record('spectrum',nf_specparam(spectrum,freqs,'maxPeaks',1,args{:}));
    record('CPM',nf_cpm(complex(signals,signals/5),'TrialDimension',3,'Verbosity','silent',args{:}));
end
save(filename,'outputs','labels','-v7');

    function record(label,value)
        % Keep the complete result including its metadata and undefined fields.
        labels{end+1} = [mode,'-',label];
        outputs{end+1} = value;
    end
end

function restore_state(savedPath,savedDirectory,savedRng)
% Undo source path selection and restore the caller's directory and RNG.
cd(savedDirectory);
path(savedPath);
rng(savedRng);
end

function equal = same_result(a,b)
% Compare complete returned structures, classes and dimensions. For ordinary
% full numeric arrays compare real and imaginary bytes separately, including
% signed zero, instead of allowing numeric conversion in isequaln.
equal = strcmp(class(a),class(b)) && isequal(size(a),size(b));
if ~equal, return; end
if isstruct(a)
    names = fieldnames(a);
    equal = isequal(names,fieldnames(b));
    if ~equal, return; end
    for item = 1:numel(a)
        for f = 1:numel(names)
            equal = same_result(a(item).(names{f}),b(item).(names{f}));
            if ~equal, return; end
        end
    end
elseif iscell(a)
    for item = 1:numel(a)
        equal = same_result(a{item},b{item});
        if ~equal, return; end
    end
elseif isnumeric(a) && ~issparse(a) && ~issparse(b)
    if isreal(a) ~= isreal(b), equal = false; return; end
    equal = isequal(typecast(real(a(:)),'uint8'),typecast(real(b(:)),'uint8'));
    if equal && ~isreal(a)
        equal = isequal(typecast(imag(a(:)),'uint8'),typecast(imag(b(:)),'uint8'));
    end
else
    equal = isequaln(a,b);
end
end
