function bundles=nf_collision_bundles(root,packages,eeglabRoot)
% Find a second distribution by its catalog entry point, including a copy
% hidden away outside the curated paths (e.g. HAPPE's complete EEGLAB).
%
% Return the embedded source, selected reference and comparison result together so
% setup can distinguish a nested mirror from an independently selected installation.
bundles=struct('owner',{},'key',{},'source',{},'reference',{},'equivalence',{},'comparison',{},'action',{});
if isempty(packages), return; end
catalog=nf_catalog();
refs=struct('key',{},'root',{},'anchor',{},'suffix',{},'markers',{});
for i=1:numel(catalog)
    rec=catalog(i); idx=find(strcmp({packages.key},rec.key),1);
    ref=''; suffix='';
    if ~isempty(idx)
        ref=nf_canonical(packages(idx).root);
        for j=1:numel(packages(idx).paths)
            p=nf_canonical(packages(idx).paths{j});
            if isfile(fullfile(p,[rec.probes{1} '.m'])) && nf_under(p,ref)
                if ~strcmp(p,ref), suffix=p(numel(ref)+2:end); end
                break
            end
        end
    end
    refs(end+1)=struct('key',rec.key,'root',ref,'anchor',[rec.probes{1} '.m'], ...
        'suffix',suffix,'markers',{rec.probes}); %#ok<AGROW>
end
if ~isempty(eeglabRoot), eeglabRoot=nf_canonical(eeglabRoot); end
refs(end+1)=struct('key','eeglab','root',eeglabRoot,'anchor','eeglab.m','suffix','','markers',{{'eeglab'}});
for i=1:numel(packages)
    owner=nf_canonical(packages(i).root); todo={owner};
    % Scan only verified package trees, including inactive nested folders. A
    % mistaken package root of "/" must never trigger machine-wide discovery.
    if isempty(fileparts(owner)) || strcmp(fileparts(owner),owner), continue; end
    while ~isempty(todo)
        d=todo{end}; todo(end)=[]; list=dir(d); names={list.name};
        for h=find(ismember({refs.anchor},names))
            ref=refs(h);
            if strcmp(ref.key,packages(i).key), continue; end
            source=d;
            if ~isempty(ref.suffix)
                suff=[filesep ref.suffix];
                if numel(d)>numel(suff) && strcmpi(d(end-numel(suff)+1:end),suff)
                    source=d(1:end-numel(suff));
                else
                    % The marker just establishes an embedded component.
                    % A complete-tree comparison can still prove equivalence.
                end
            end
            if strcmp(source,owner) || strcmp(source,ref.root) || any(strcmp({packages.root},source)), continue; end
            % For single ambiguous marker functions, require the package name
            % in the directory unless comparing against a real provider.
            [~,leaf]=fileparts(source);
            if isempty(ref.root) && numel(ref.markers)==1 && ~strcmp(ref.key,'eeglab') && isempty(strfind(lower(leaf),lower(ref.key))), continue; end
            equal='unverified'; action='keep scoped'; comparison=struct([]);
            if ~isempty(ref.root)
                comparison=nf_collision_content('compare',source,ref.root);
                equal=comparison.equivalence;
                if strcmp(equal,'identical') && nf_collision_owned(root,source), action='candidate for quarantine'; end
            end
            bundles(end+1)=struct('owner',packages(i).key,'key',ref.key,'source',source, ...
                'reference',ref.root,'equivalence',equal,'comparison',comparison,'action',action); %#ok<AGROW>
        end
        for j=find([list.isdir])
            n=list(j).name;
            if isempty(n) || n(1)=='.' || any(n(1)=='+@') || any(strcmp(n,{'private','redundant'})), continue; end
            child=fullfile(d,n);
            if ~strcmp(nf_canonical(child),child) || any(strcmp({packages.root},child)), continue; end
            todo{end+1}=child; %#ok<AGROW>
        end
    end
end
end
