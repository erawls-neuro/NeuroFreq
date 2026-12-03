function out = nf_deploy_addons(root)
% Observe selected paths on disk without executing EEGLAB/plugin startup or
% mistaking a downloaded dormant package for an available analysis provider.
%
% Return catalog availability, entry-point locations and local plugin directories as
% observed on disk; startup uses this record to describe the configured installation.
records=nf_catalog();
row=struct('key','','name','','status','','available',false,'root','','entryPoints',{{}}, ...
    'missing',{{}},'missingFiles',{{}},'selectionStatus','');
out=struct('catalog',repmat(row,0,1),'eeglabRoot','','eeglabPlugins',{{}}, ...
    'localAddonDirectories',{{}},'configurationFile','','notes',{{}});
out.localAddonDirectories=child_dirs(fullfile(root,'addons'));
config=struct(); file=nf_runtime_file(root);
if isfile(file)
    out.configurationFile=file;
    try
        saved=load(file,'config');
        if ~isfield(saved,'config') || ~isstruct(saved.config) || ~isscalar(saved.config) || ...
                ~isfield(saved.config,'scopePaths') || ~iscellstr(saved.config.scopePaths)
            error('NeuroFreq:AddonSelection','Invalid installer provider selection.');
        end
        config=saved.config;
    catch problem
        out.notes={problem.message};
    end
end
paths={};
if isfield(config,'scopePaths')
    paths=cellfun(@(s) absolute(s,root),config.scopePaths,'UniformOutput',false);
    paths=paths(cellfun(@isfolder,paths));
end
if isfield(config,'eeglabRoot') && ischar(config.eeglabRoot) && ~isempty(config.eeglabRoot)
    out.eeglabRoot=absolute(config.eeglabRoot,root);
    out.eeglabPlugins=child_dirs(fullfile(out.eeglabRoot,'plugins'));
end
% A concrete first definition must belong to the package's approved paths
% (including any exact mirror retained during collision review). Additional
% tables/data required by the catalog are checked in the actual package root.
if exist('OCTAVE_VERSION','builtin'), extensions={'.oct',['.' mexext],'.m'};
else, extensions={['.' mexext],'.p','.m'}; end
selection=isfield(config,'addons') && isstruct(config.addons) && ...
    all(isfield(config.addons,{'key','status','available','root','paths'}));
lookup=unique([nf_source_dirs(root) paths(:)'],'stable');
for i=1:numel(records)
    d=records(i);
    r=row; r.key=d.key; r.name=d.name;
    allowed=paths; approved=true;
    if selection
        index=find(strcmp({config.addons.key},d.key));
        approved=false; allowed={};
        if isscalar(index)
            saved=config.addons(index); r.selectionStatus=saved.status;
            approved=isequal(saved.available,true);
            if ~isempty(saved.root), r.root=absolute(saved.root,root); end
            if iscellstr(saved.paths)
                allowed=cellfun(@(s) absolute(s,root),saved.paths,'UniformOutput',false);
            end
        end
    end
    for j=1:numel(d.probes)
        file=first(lookup,d.probes{j},extensions);
        if isempty(file) || ~any(strcmp(allowed,fileparts(file)))
            r.missing{end+1}=d.probes{j};
        else
            r.entryPoints{end+1}=file;
        end
    end
    if selection
        for j=1:numel(d.requiredFiles)
            rel=d.requiredFiles{j};
            if isempty(r.root) || ~isfile(fullfile(r.root,rel)), r.missingFiles{end+1}=rel; end
        end
    end
    r.available=approved && isempty(r.missing) && isempty(r.missingFiles);
    if r.available && selection, r.status='available';
    elseif r.available, r.status='entry-points-present';
    elseif isempty(r.entryPoints), r.status='no-selected-entry-points';
    elseif ~approved, r.status='unavailable-at-install';
    else, r.status='partial'; end
    out.catalog(end+1,1)=r;
end
end

function file=first(paths,name,ext)
% Search selected folders and allowed extensions in order for the first implementation
% of a probe.
file='';
for i=1:numel(paths)
    for j=1:numel(ext)
        p=fullfile(paths{i},[name ext{j}]);
        if isfile(p), file=p; return; end
    end
end
end

function names=child_dirs(folder)
% List sorted visible child directories for reporting installed plugins or local
% add-ons.
names={};
if ~isfolder(folder), return; end
listing=dir(folder);
for i=1:numel(listing)
    name=listing(i).name;
    if listing(i).isdir && ~isempty(name) && name(1)~='.'
        names{end+1,1}=name; %#ok<AGROW>
    end
end
names=sort(names);
end

function value=absolute(value,root)
% Expand a relative configured provider location against the installation root before
% inspecting its entry points.
if isempty(regexp(value,'^([/\\]|[A-Za-z]:[/\\])','once')), value=fullfile(root,value); end
end
