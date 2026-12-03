function records = hnf_preprocessing_sources(names)
% HNF_PREPROCESSING_SOURCES  Record the functions visible to a preprocessing stage.
% names is a cell row of entry points. records follows that order, including
% unresolved names, whose paths are empty. WHICH observes the current NF
% provider scope without loading vendor code. nf_init and nf_run own release
% integrity, package selection and shadow handling. Blank identity fields
% preserve the report layout for readers of earlier preprocessing ledgers.
%
% Preserve input order so each report name can be paired with the corresponding
% resolved implementation in the configured path.
entry = struct('name', '', 'path', '', 'sha256', '', 'release', '', ...
    'commit', '', 'inputArity', NaN, 'outputArity', NaN);
records = repmat(entry, 1, numel(names));
for index = 1:numel(names)
    records(index).name = names{index};
    records(index).path = which(names{index});
end
end
