function report = nf_deploy_integrity(root)
% Offline release verification. Even a modified file with preserved size and
% timestamps must be reported. A damaged baseline is never regenerated here.
%
% verified records whether the scan completed. ok additionally requires all manifest
% entries to match and no unexpected or unsafe paths. Preserve path lists and read
% errors for diagnosis.
report=struct('verified',false,'ok',false,'expectedCount',0,'checkedCount',0, ...
    'missing',{{}},'modified',{{}},'added',{{}},'unsafe',{{}},'errors',{{}}, ...
    'manifest',fullfile(root,'nf_release_manifest.tsv'),'manifestDigest','','problem','','addons',[]);
try
    [paths,hashes]=nf_read_release_manifest(root);
    report.manifestDigest=nf_release_sha256(report.manifest);
    report.expectedCount=numel(paths);
    scan=nf_release_scan(root,paths);
    [found,order]=ismember(paths,scan.paths);
    report.missing=paths(~found);
    both=find(found);
    report.modified=paths(both(~strcmp(hashes(both),scan.hashes(order(both)))));
    report.added=scan.added; report.unsafe=scan.unsafe; report.errors=scan.errors;
    report.checkedCount=sum(found);
    report.verified=isempty(report.errors);
    report.ok=report.verified && isempty(report.modified) && isempty(report.missing) ...
        && isempty(report.unsafe) && isempty(report.added);
catch problem
    report.problem=problem.message;
end
critical={'private/nf_deploy_addons.m','private/nf_catalog.m','private/nf_source_dirs.m', ...
    'private/nf_runtime_file.m'};
changed=[report.missing(:);report.modified(:);report.unsafe(:)];
if report.verified && ~any(ismember(critical,changed))
    try
        report.addons=nf_deploy_addons(root);
        return
    catch problem
        note=problem.message;
    end
else
    note='Addon discovery skipped because its source or release baseline could not be verified.';
end
report.addons=struct('catalog',struct([]),'eeglabRoot','','eeglabPlugins',{{}}, ...
    'localAddonDirectories',{{}},'configurationFile','','notes',{{note}});
end
