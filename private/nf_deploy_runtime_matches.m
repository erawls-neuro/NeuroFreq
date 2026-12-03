function ok = nf_deploy_runtime_matches(root,verifiedDigest)
% Recheck bytes of dispatchable NF code, native build inputs, settings and
% analysis assets before reusing a session audit. Cached metadata comes only
% from the release manifest. Local executable file bytes are always reread.
% Also check for new public definitions, private/package/class directories,
% links and removed directories. The caller runs a full audit on mismatch.
%
% Return false when inputs cannot be verified. The caller then performs the fuller
% initialization audit for diagnostics.
persistent priorRoot priorDigest paths hashes dirs expectedNames
ok=false; file=fullfile(root,'nf_release_manifest.tsv');
if nargin<2, verifiedDigest=''; end
try
    if nf_release_link(file), return; end
    digest=nf_release_sha256(file);
    if ~isempty(verifiedDigest) && ~strcmp(verifiedDigest,digest), return; end
    if ~strcmp(priorRoot,root) || ~strcmp(priorDigest,digest)
        [entries,signatures]=nf_read_release_manifest(root);
        include=cellfun(@nf_deploy_entry,entries);
        rel=entries(include); sig=signatures(include);
        parents={''};
        for i=1:numel(rel)
            s=rel{i};
            for k=find(s=='/'), parents{end+1}=s(1:k-1); end %#ok<AGROW>
        end
        newDirs=unique(parents,'stable');
        observed=cell(size(newDirs));
        % Direct, manifest-listed files and namespace directories that may
        % legitimately appear under each of the runtime search locations.
        for k=1:numel(newDirs)
            prefix=newDirs{k}; if ~isempty(prefix), prefix=[prefix '/']; end
            if isempty(prefix), descendants=entries;
            else, descendants=entries(strncmp(entries,prefix,length(prefix))); end
            tails=cellfun(@(s) strtok(s(numel(prefix)+1:end),'/'),descendants,'UniformOutput',false);
            observed{k}=unique(tails);
        end
        paths=cellfun(@(s) fullfile(root,strrep(s,'/',filesep)),rel,'UniformOutput',false);
        hashes=sig; dirs=newDirs; expectedNames=observed;
        priorRoot=root; priorDigest=digest;
    end
    % Directory listings do not use stored modification times. An extra
    % function with a preserved timestamp still changes this set of names.
    for k=1:numel(dirs)
        folder=fullfile(root,strrep(dirs{k},'/',filesep));
        if nf_release_link(folder), return; end
        if exist('OCTAVE_VERSION','builtin')
            [listing,err]=readdir(folder); if err, return; end
        else
            f=javaObject('java.io.File',folder);
            if ~f.isDirectory() || ~f.canRead(), return; end
            listing=cellfun(@char,cell(f.list()),'UniformOutput',false);
        end
        unknown=setdiff(listing,expectedNames{k});
        for j=1:numel(unknown)
            name=unknown{j};
            if any(strcmp(name,{'.','..','nf_release_manifest.tsv'})), continue; end
            rel=name;
            if ~isempty(dirs{k}), rel=[dirs{k} '/' name]; end
            if nf_deploy_entry(rel) || strcmp(name,'private') || ~isempty(regexp(name,'^[+@]','once'))
                return
            end
        end
    end
    for i=1:numel(paths)
        if nf_release_link(paths{i}) || ~strcmp(nf_release_sha256(paths{i}),hashes{i}), return; end
    end
    ok=true;
catch
    % A file can disappear between directory listing and open. The full audit
    % supplies a path and error details instead of letting a cached run proceed.
end
end
