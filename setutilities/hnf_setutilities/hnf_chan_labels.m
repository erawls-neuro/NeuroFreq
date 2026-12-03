function labels = hnf_chan_labels(chanlocs)
% HNF_CHAN_LABELS  Read channel labels in stored order for matching input electrode layouts.

nChan = numel(chanlocs);
labels = cell(nChan, 1);

for i = 1:nChan
    if isstruct(chanlocs(i)) == 1
        if isfield(chanlocs(i), 'labels') == 1
            labels{i} = chanlocs(i).labels;
        elseif isfield(chanlocs(i), 'label') == 1
            labels{i} = chanlocs(i).label;
        else
            labels{i} = sprintf('Ch%d', i);
        end
    else
        labels{i} = sprintf('Ch%d', i);
    end
end

end
