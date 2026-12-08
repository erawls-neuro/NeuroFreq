function [EEG, details] = hnf_ica_subtract(EEG, rejected, varargin)
% HNF_ICA_SUBTRACT  Remove classified components and preserve PCA residuals.
% [EEG,details]=hnf_ica_subtract(EEG,rejected) uses EEGLAB pop_subcomp for
% component bookkeeping. A square decomposition retains the provider's
% normal reconstruction and rounding. For rectangular ICA, only the rejected
% components are subtracted from the original sensor data. Consequently any
% signal outside the fitted training subspace remains in the recording.
%
% With W=icaweights*icasphere and A=icawinv, the rectangular numerical
% operation is Xclean=X-A(:,rejected)*W(rejected,:)*X. This matters when ICA
% was fitted on high-pass/epoch-selected data and is applied to the original
% continuous recording. Reconstruction from retained components alone would
% project that recording into the training subspace.
%
% Data outside icachansind, the storage class, sample order and epoch shape
% are preserved. The residual correction uses sample blocks; pop_subcomp
% still performs its ordinary full-recording projection and may allocate
% corresponding temporaries. Empty rejected lists leave the entire EEG
% structure untouched. At least one component must remain, matching the
% public nf_cleanic policy when a classifier rejects every component.
% Arithmetic is inherited from the caller and defaults to 'standard' at the top level.
[~,~,arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,0); %#ok<NASGU>
componentCount = 0;
if isfield(EEG,'icaweights'), componentCount = size(EEG.icaweights,1); end
details = struct('method','none','nComponentsBefore',componentCount, ...
    'nRejected',numel(rejected),'nComponentsAfter',componentCount, ...
    'residualPreserved',false);
if isempty(rejected), return; end
if ~isnumeric(rejected) || ~isreal(rejected) || ~isvector(rejected) || ...
        any(~isfinite(rejected)) || any(rejected~=fix(rejected)) || ...
        any(rejected<1 | rejected>componentCount) || ...
        numel(unique(rejected))~=numel(rejected)
    error('nf_cleanic:InvalidSubtractionComponents', ...
        'Rejected components must be unique valid component indices.');
end
rejected = reshape(rejected,1,[]);
if numel(rejected)==componentCount
    error('nf_cleanic:AllComponentsRejected', ...
        'ICA subtraction requires at least one retained component.');
end
channels = reshape(EEG.icachansind,1,[]);
if ~isnumeric(EEG.data) || ~isfloat(EEG.data) || ~isreal(EEG.data) || ...
        isempty(channels) || any(channels<1 | channels>EEG.nbchan) || ...
        any(channels~=fix(channels)) || numel(unique(channels))~=numel(channels)
    error('nf_cleanic:InvalidSubtractionData', ...
        'ICA subtraction requires real floating data and valid channel indices.');
end
rectangular = componentCount < numel(channels);
if rectangular
    originalData = EEG.data;
    mixing = double(EEG.icawinv(:,rejected));
    unmixing = double(EEG.icaweights(rejected,:))*double(EEG.icasphere);
    if ~isequal(size(mixing),[numel(channels) numel(rejected)]) || ...
            ~isequal(size(unmixing),[numel(rejected) numel(channels)])
        error('nf_cleanic:InvalidSubtractionModel', ...
            'The ICA matrices do not match the selected channel montage.');
    end
end
% Keep the installed provider's component-index updates and metadata rules.
% Its numerical projection is replaced below only for rectangular models.
EEG = pop_subcomp(EEG,rejected,0);
EEG.icaact = [];
details.method = 'vendor-keep-reconstruction';
details.nComponentsAfter = size(EEG.icaweights,1);
if rectangular
    source = reshape(originalData,EEG.nbchan,[]);
    clean = source;
    blockLength = max(1,floor(2^20/numel(channels)));
    for first = 1:blockLength:size(source,2)
        columns = first:min(first+blockLength-1,size(source,2));
        values = double(source(channels,columns));
        values = values-mixing*(unmixing*values);
        if any(~isfinite(values(:)))
            error('nf_cleanic:NonfiniteComponentSubtraction', ...
                'The rejected-component projection produced nonfinite data.');
        end
        values = cast(values,class(originalData));
        if any(~isfinite(values(:)))
            error('nf_cleanic:NonfiniteComponentSubtraction', ...
                'The rejected-component projection exceeds the data storage range.');
        end
        clean(channels,columns) = values;
    end
    EEG.data = reshape(clean,size(originalData));
    details.method = 'residual-preserving-subtraction';
    details.residualPreserved = true;
end
end
