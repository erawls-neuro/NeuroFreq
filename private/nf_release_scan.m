function scan = nf_release_scan(root,expected)
% Package mode inventories a clean staged export. Audit mode hashes only
% files listed in the shipped manifest and reports new directories once.
% Neither operation follows directory or file links.
%
% Return paths and hashes in corresponding order alongside separate unexpected, unsafe
% and unreadable entries for integrity reporting.
packaging = nargin<2;
root=nf_canonical(root);
if ~isfolder(root), error('NeuroFreq:IntegrityRoot','Missing NF root: %s',root); end
paths={}; hashes={}; unsafe={}; failures={}; added={};
if ~packaging
    entries=containers.Map(expected,true(size(expected)));
    parentPaths={};
    for i=1:numel(expected)
        entry=expected{i};
        for k=find(entry=='/'), parentPaths{end+1}=entry(1:k-1); end %#ok<AGROW>
    end
    parentPaths=unique(parentPaths);
    folders=containers.Map('KeyType','char','ValueType','logical');
    if ~isempty(parentPaths), folders=containers.Map(parentPaths,true(size(parentPaths))); end
end
visit(root,'');
[paths,idx]=sort(paths(:)); hashes=hashes(:);
scan=struct('paths',{paths},'hashes',{hashes(idx)},'added',{sort(added(:))}, ...
    'unsafe',{sort(unsafe(:))},'errors',{failures(:)});

    function visit(folder,prefix)
    % Traverse a release subtree using portable relative keys, recording links and I/O
    % failures before hashing eligible ordinary files.
        try
            if exist('OCTAVE_VERSION','builtin')
                [names,err,msg]=readdir(folder);
                if err~=0, error('NeuroFreq:IntegrityRead','%s',msg); end
            else
                file=javaObject('java.io.File',folder);
                list=file.list();
                if isempty(list) && ~file.canRead(), error('NeuroFreq:IntegrityRead','Directory unreadable'); end
                names=cell(list);
            end
        catch problem
            failures{end+1}=sprintf('%s: %s',folder,problem.message); return
        end
        for j=1:numel(names)
            name=char(names{j});
            if any(strcmp(name,{'.','..'})), continue; end
            key=[prefix name];
            if excluded(key,name), continue; end
            disk=fullfile(folder,name);
            if ~nf_release_path(key) || nf_release_link(disk)
                unsafe{end+1}=key; continue
            end
            if isfolder(disk)
                if packaging || isKey(folders,key)
                    visit(disk,[key '/']);
                else
                    added{end+1}=[key '/'];
                end
            elseif packaging || isKey(entries,key)
                if ~isfile(disk)
                    unsafe{end+1}=key; continue
                end
                try
                    digest=nf_release_sha256(disk);
                    paths{end+1}=key;
                    hashes{end+1}=digest;
                catch problem
                    failures{end+1}=sprintf('%s: %s',key,problem.message);
                end
            else
                added{end+1}=key;
            end
        end
    end
end

function yes=excluded(key,name)
% Identify local deployment state, generated metadata, editor artifacts and other
% paths outside the release baseline.
yes=any(strcmp(name,{'.git','.hg','.svn','.DS_Store','Thumbs.db','__pycache__'})) || ...
    strcmp(key,'nf_release_manifest.tsv') || strcmp(key,'addons') || ...
    (~isempty(regexp(key,'^dependencies/','once')) && ~strcmp(key,'dependencies/readme_dependencies.txt')) || ...
    (~isempty(regexp(key,'^sandbox/','once')) && ~strcmp(key,'sandbox/README.md')) || ...
    ~isempty(regexp(name,'(\.asv|~)$','once'));
end
