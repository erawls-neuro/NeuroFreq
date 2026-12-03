function output = hnf_design_tfset(tf,design,runner,chanlocs,freqs,times,kind)
% HNF_DESIGN_TFSET  Apply a prepared Pearson or GLM design to a TF set.
%   RUNNER accepts one observation-first numeric array and its three map
%   axes. The caller controls the statistic and the random draws. Walk
%   power before phase, then fields and conditions in stored order, so a
%   fixed random seed gives the same draws as individual fits in that order.
tf = hnf_stats_measures(hnf_stats_layout(tf));
caller = ['nf_' kind '_TFCE'];
if isempty(chanlocs) && isfield(tf,'chanlocs'), chanlocs = tf.chanlocs; end
if isempty(freqs) && isfield(tf,'freqs'), freqs = tf.freqs; end
if isempty(times) && isfield(tf,'times'), times = tf.times; end
mode = hnf_design_tf_mode(tf);
if strcmpi(mode,'stat')
    error([caller ':BadInput'],'Input is a statistic set. Supply raw subject/trial-level data.');
end
[groups,fields] = hnf_design_groups(tf);
if isempty(groups)
    error([caller ':NoFields'],'No power/phase fields found in TF struct.');
end
output.method = 'tfce';
output.type = [kind '_tfset'];
output.tf_mode = mode;
output.corrvar = design.original;
output.designTab = design.table;
output.fixedNames = design.names;
output.droppedVars = design.dropped;
for key = {'scale','aggtype'}
    value = '';
    if isfield(tf,key{1}) && ischar(tf.(key{1})), value = tf.(key{1}); end
    output.(['source_' key{1}]) = value;
end
if ~isempty(times), output.times = times; end
if ~isempty(freqs), output.freqs = freqs; end
if ~isempty(chanlocs), output.chanlocs = chanlocs; end

average = strcmpi(mode,'avg');
labels = {};
if average && isfield(tf,'conds') && iscell(tf.conds), labels = tf.conds(:)'; end
rows = size(design.matrix,1);
for g = 1:numel(groups)
    group = groups{g};
    output.(group) = struct();
    names = fields.(group);
    for j = 1:numel(names)
        name = names{j};
        data = tf.(group).(name);
        if ~isnumeric(data) || isempty(data), continue; end
        if average
            [data,n,c,f,t,k] = hnf_design_avg_layout(data,tf,chanlocs,freqs,times,caller);
        else
            [data,n,c,f,t] = hnf_design_trial_layout(data,tf,chanlocs,freqs,times,caller);
            k = 1;
        end
        if rows ~= n
            error([caller ':DesignMismatch'], ...
                'Design rows (%d) do not match observations (%d) for %s.%s.',rows,n,group,name);
        end
        field = struct();
        if average
            if isempty(labels), labels = hnf_design_labels('cond',k); end
            % Human labels can collide after sanitizing e.g. punctuation.
            keys = cellfun(@matlab.lang.makeValidName,labels,'UniformOutput',false);
            keys = matlab.lang.makeUniqueStrings(keys);
            field.conds_raw = labels;
            field.conds = keys;
        else
            keys = {'all'};
        end
        field.results = struct();
        for slice = 1:k
            observations = reshape(data(:,:,:,:,slice),n,c,f,t);
            fit = runner(observations,chanlocs,freqs,times);
            % Keep the numeric result schema. The enclosing set already
            % carries the design, while arrays of raw inputs would dominate
            % the size of a multi-measure return value.
            for key = {'power','data','corrvar','designTab','obs','sd'}
                if isfield(fit,key{1}), fit.(key{1}) = []; end
            end
            field.results.(keys{slice}) = fit;
        end
        output.(group).(name) = field;
    end
end
end

function mode = hnf_design_tf_mode(tfset)
% Read the aggregation mode for a correlation or GLM design. A statistic
% tag takes precedence. Untagged legacy sets with condition labels are
% treated as averages. Remaining legacy inputs are interpreted as trials.
for field = {'scale','aggtype'}
    if isfield(tfset,field{1}) && ischar(tfset.(field{1})) && strcmpi(tfset.(field{1}),'stat')
        mode = 'stat';
        return
    end
end
for field = {'aggtype','scale'}
    if isfield(tfset,field{1}) && any(strcmpi(tfset.(field{1}),{'avg','singletrial'}))
        mode = tfset.(field{1});
        return
    end
end
if isfield(tfset,'conds') && iscell(tfset.conds) && ~isempty(tfset.conds)
    mode = 'avg';
else
    mode = 'singletrial';
end
end

function [groupList,fieldMap] = hnf_design_groups(tfset)
% Enumerate nonempty measure structures in historical output order. Return
% column cell arrays of names so the result can be traversed field by field.
groupList = {};
fieldMap = struct();
for group = {'power','phase'}
    key = group{1};
    if isfield(tfset,key) && isstruct(tfset.(key))
        names = fieldnames(tfset.(key));
        if ~isempty(names)
            groupList{end+1,1} = key; %#ok<AGROW>
            fieldMap.(key) = names;
        end
    end
end
end

function [Xsf, nObs, nChan, nFreq, nTime, nConds] = hnf_design_avg_layout(X, tfset, chanlocs, faxis, taxis, caller)
% Resolve an average measure to
% subject-by-channel-by-frequency-by-time-by-condition. A canonical
% subject-first marker takes precedence. A four-dimensional legacy array
% represents one subject. For five dimensions, use supplied axes to
% distinguish first and last subject positions.

if isempty(chanlocs) == 0
    nChan = numel(chanlocs);
else
    nChan = size(X, 1);
end

if isempty(faxis) == 0
    nFreq = numel(faxis);
else
    nFreq = size(X, 2);
end

if isempty(taxis) == 0
    nTime = numel(taxis);
else
    nTime = size(X, 3);
end

nConds = [];

if isfield(tfset, 'conds') == 1
    if iscell(tfset.conds) == 1
        if isempty(tfset.conds) == 0
            nConds = numel(tfset.conds);
        end
    end
end

if isfield(tfset,'nf_stats_subject_first') && tfset.nf_stats_subject_first
    Xsf = X;
    [nObs,nChan,nFreq,nTime,nConds] = size(X);
    return
end
if ndims(X) == 4

    if isempty(nConds) == 1
        nConds = size(X, 4);
    end

    if size(X, 1) ~= nChan
        error([caller ':BadShape'], 'Avg field channel dimension mismatch.');
    end

    if size(X, 2) ~= nFreq
        error([caller ':BadShape'], 'Avg field frequency dimension mismatch.');
    end

    if size(X, 3) ~= nTime
        error([caller ':BadShape'], 'Avg field time dimension mismatch.');
    end

    if size(X, 4) ~= nConds
        error([caller ':BadShape'], 'Avg field condition dimension mismatch.');
    end

    Xsf = reshape(X, 1, nChan, nFreq, nTime, nConds);

elseif ndims(X) == 5

    if isempty(nConds) == 1
        nConds = size(X, 5);
    end

    sz = size(X);

    % Two supported layouts:
    %   A) sub x chan x freq x time x cond
    %   B) chan x freq x time x cond x sub

    isA = false;
    isB = false;

    if sz(2) == nChan && sz(3) == nFreq && sz(4) == nTime && sz(5) == nConds
        isA = true;
    end

    if sz(1) == nChan && sz(2) == nFreq && sz(3) == nTime && sz(4) == nConds
        isB = true;
    end

    if isA == 1
        Xsf = X;
    elseif isB == 1
        Xsf = hnf_arithmetic_compute('permute',X, [5 1 2 3 4]);
    else
        error([caller ':BadShape'], ...
            'Unrecognized avg field layout. Supported: sub x chan x freq x time x cond OR chan x freq x time x cond x sub.');
    end

else
    error([caller ':BadShape'], 'Avg fields must be 4D or 5D.');
end

nObs = size(Xsf, 1);

end

function [Xobs, nObs, nChan, nFreq, nTime] = hnf_design_trial_layout(X, tfset, chanlocs, faxis, taxis, caller)
% Resolve a trial measure to trial-by-channel-by-frequency-by-time. Metadata
% reconstructs singleton sensor axes before the supplied axes are checked.
% Report shape errors using the wrapper's public identifier.
X = hnf_stats_trial_grid(X,tfset,chanlocs,faxis,taxis);

if isempty(chanlocs) == 0
    nChan = numel(chanlocs);
else
    nChan = size(X, 1);
end

if isempty(faxis) == 0
    nFreq = numel(faxis);
else
    nFreq = size(X, 2);
end

if isempty(taxis) == 0
    nTime = numel(taxis);
else
    nTime = size(X, 3);
end

if ndims(X) ~= 4
    error([caller ':BadShape'], 'Single-trial fields must be 4D (chan x freq x time x trial).');
end

if size(X, 1) ~= nChan
    error([caller ':BadShape'], 'Single-trial field channel dimension mismatch.');
end

if size(X, 2) ~= nFreq
    error([caller ':BadShape'], 'Single-trial field frequency dimension mismatch.');
end

if size(X, 3) ~= nTime
    error([caller ':BadShape'], 'Single-trial field time dimension mismatch.');
end

Xobs = hnf_arithmetic_compute('permute',X, [4 1 2 3]);

nObs = size(Xobs, 1);

end
