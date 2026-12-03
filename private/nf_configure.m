function report = nf_configure(root, report)
% Configure the copy that will actually run. Keep machine-specific state in
% one untracked folder. Third-party packages and MATLAB paths never belong
% in the reference inventory used to verify a GitHub release.
%
% Select package providers, audit their combined paths and publish the runtime
% profile. Keep the transaction receipt available if setup fails before publication.
cache = fullfile(root, 'dependencies', '_nf_local');
if ~strcmp(nf_canonical(cache), cache)
    error('NeuroFreq:LinkedCache', ...
        'The installer cache resolves to another location. Inspect %s before installing.', cache);
end
if ~isfolder(cache)
    [ok, message] = mkdir(cache);
    if ~ok, error('NeuroFreq:Cache', 'Cannot create %s. %s', cache, message); end
end

fprintf('\nEEGLAB\n');
if ~isfield(report,'dependencyMode'), report.dependencyMode='select'; end
[eeglabRoot, privateEEGLAB, report.eeglab] = nf_eeglab(root,report.dependencyMode);
fprintf('%s\n', report.eeglab);
fprintf('\nNeuroFreq dependencies and EEGLAB plugins\n');
[report.dependencies, paths, packages] = nf_dependencies(root, eeglabRoot, privateEEGLAB,report.dependencyMode);

% nf_run temporarily adds the chosen providers before dispatching a call.
% Store local paths relative to this checkout so a moved NF folder still works.
% Plugin and dependency directories precede EEGLAB's general function folders.
eegPaths = {};
if ~isempty(eeglabRoot), eegPaths = nf_eeglab_paths(eeglabRoot); end
paths = unique([paths(:); eegPaths(:)], 'stable');
fprintf('\nAuditing dependency collisions before activating providers\n');
[paths,report.collisions]=nf_dependency_collisions(root,paths,'apply',eeglabRoot,packages);
% If feature detection or runtime publication fails after a quarantine,
% keep the previous configuration's referenced files usable. The renamed
% runtime file is the commit point for this install, shared by both paths.
tx=report.collisions.transaction;
if ~isempty(tx)
    undo=onCleanup(@() nf_undo_unpublished(root,tx)); %#ok<NASGU>
end
excluded=report.collisions.excludedPaths;
config.collisionExcluded=cellfun(@(p) nf_portable_path(p,root),excluded,'UniformOutput',false);
config.providerRoots=cellfun(@(p) nf_portable_path(p,root),{packages.root},'UniformOutput',false);
if ~isempty(eeglabRoot), config.providerRoots{end+1}=nf_portable_path(eeglabRoot,root); end
% A losing provider directory can contribute other public routines. MATLAB
% gives the current directory precedence, so prohibit launching from there.
losses=report.collisions.findings;
config.collisionCwd={};
for i=1:numel(losses)
    other=losses(i).other;
    if isfile(other) && ~strcmp(other,losses(i).winner)
        config.collisionCwd{end+1}=nf_portable_path(fileparts(other),root); %#ok<AGROW>
    end
end
config.collisionCwd=unique(config.collisionCwd,'stable');
config.collisionTransaction=report.collisions.transaction;
config.dependencyMode=report.dependencyMode;
config.addons=nf_addon_records(root,packages,paths,report.collisions,report.dependencies);
report.addons=config.addons;
eegActive=~isempty(eeglabRoot) && any(cellfun(@(p) strcmp(nf_canonical(p),nf_canonical(eeglabRoot)),paths));
if ~eegActive && ~isempty(eeglabRoot)
    report.eeglab=[report.eeglab ' Excluded from the active path by collision review.'];
    eeglabRoot=''; privateEEGLAB=false;
end
config.dependencyComplete=eegActive && all([config.addons.available]);
report.dependencyComplete=config.dependencyComplete;
fprintf('\nRuntime feature availability\n');
report.features = nf_check_features(paths, root, eeglabRoot,config);
config.features=report.features;
config.scopePaths = cellfun(@(p) nf_portable_path(p, root), paths, ...
    'UniformOutput', false);
config.eeglabRoot = nf_portable_path(eeglabRoot, root);
config.privateEEGLAB = privateEEGLAB;

fprintf('\nOptional native NeuroFreq kernels\n');
if ~isfield(report,'nativeMode'), report.nativeMode='auto'; end
if isfile(fullfile(root,'private','nf_deploy_native.m')) || isfile(fullfile(root,'nf_deploy_native.m'))
    config.native=struct('mode',report.nativeMode,'abi',nf_native_abi(),'targets',struct([]));
    previousFile=nf_runtime_file(root);
    if isfile(previousFile)
        prior=load(previousFile,'config');
        if isfield(prior,'config') && isfield(prior.config,'native') && ...
                isfield(prior.config.native,'mode') && strcmp(prior.config.native.mode,report.nativeMode)
            config.native=prior.config.native;
        end
    end
    report.native=cell(0,3); % First initialization builds per-user ABI targets.
else
    [config.native,report.native] = nf_native_build(root,report.nativeMode);
end

% A failed write must leave the last usable configuration intact. A temporary
% file in the same folder can be renamed over runtime.mat in one operation.
staged = [tempname(cache) '.mat'];
cleanup = onCleanup(@() nf_remove_temp_file(staged)); %#ok<NASGU>
% The full collision inventory can include a vendor's embedded directory
% listings. Read it on demand; normal execution loads only 'config'.
collisionAudit=report.collisions;
save(staged,'config','collisionAudit','-v7');
source = javaObject('java.io.File', staged);
target = javaObject('java.io.File', nf_runtime_file(root, true));
options = javaArray('java.nio.file.CopyOption', 2);
options(1) = javaMethod('valueOf', 'java.nio.file.StandardCopyOption', 'REPLACE_EXISTING');
options(2) = javaMethod('valueOf', 'java.nio.file.StandardCopyOption', 'ATOMIC_MOVE');
javaMethod('move', 'java.nio.file.Files', source.toPath(), target.toPath(), options);

report.configured = true;
fprintf('\nNeuroFreq configuration saved. Dependency results:\n');
for i = 1:size(report.dependencies, 1)
    fprintf('  %s [%s]: %s\n', report.dependencies{i, 1},config.addons(i).status,report.dependencies{i, 2});
end

fprintf(['\nRun an NF function with its configured dependencies:\n' ...
    '  EEG = nf_run(''nf_filter'', EEG);\n' ...
    'Run a pipeline containing ordinary nf_* calls:\n' ...
    '  nf_run(@my_analysis);\n']);
end

function addons=nf_addon_records(root,packages,paths,audit,rows)
% Retain skipped catalog entries as well as selected and usable providers.
% A dependency can lose a byte-identical entry point to its retained twin.
%
% Preserve each add-on's catalog key, selected root, probes, status and public paths
% for startup reporting.
catalog=nf_catalog();
empty=struct('key','','name','','root','','paths',{{}},'probes',{{}}, ...
    'available',false,'status','','detail','');
addons=repmat(empty,size(catalog));
for i=1:numel(catalog)
    d=catalog(i); a=empty; a.key=d.key; a.name=d.name; a.probes=d.probes; a.detail=rows{i,2};
    j=find(strcmp({packages.key},d.key),1);
    if isempty(j)
        a.status='unavailable';
    else
        pkg=packages(j); a.root=nf_portable_path(pkg.root,root);
        active=intersect(pkg.paths,paths,'stable');
        expected=cell(size(d.probes));
        % Check the actual first public definition against this package.
        % A different implementation with the same name fails this probe.
        lookup=[nf_source_dirs(root),paths(:)'];
        for n=1:numel(d.probes)
            name=d.probes{n};
            winner=first_definition(lookup,name);
            if isempty(winner), continue; end
            folder=fileparts(winner);
            if any(strcmp(active,folder)) || known_mirror(pkg,winner,audit)
                expected{n}=folder;
            end
        end
        a.available=all(~cellfun(@isempty,expected));
        if a.available, a.status='available'; else, a.status='incomplete-after-collision-review'; end
        resolved=expected(~cellfun(@isempty,expected));
        exported=unique([active(:);resolved(:)],'stable');
        a.paths=cellfun(@(p) nf_portable_path(p,root),exported,'UniformOutput',false);
    end
    addons(i)=a;
end
end

function file=first_definition(paths,name)
% Find the first existing provider entry point in ordered paths using the runtime's
% executable extensions.
file='';
if exist('OCTAVE_VERSION','builtin'), ext={'.oct',['.' mexext],'.m'};
else, ext={['.' mexext],'.p','.m'}; end
for i=1:numel(paths)
    for j=1:numel(ext)
        candidate=fullfile(paths{i},[name ext{j}]);
        if isfile(candidate), file=nf_canonical(candidate); return; end
    end
end
end

function yes=known_mirror(pkg,winner,audit)
% Consult the collision audit before attributing a winning implementation outside the
% selected package to an equivalent mirror.
yes=false;
for i=1:numel(audit.moves)
    move=audit.moves(i);
    if strcmp(move.kind,'file') && strcmp(winner,move.reference)
        original=move.source;
    elseif strcmp(move.kind,'directory') && nf_under(winner,move.reference)
        original=fullfile(move.source,winner(numel(move.reference)+2:end));
    else
        continue
    end
    if any(strcmp(pkg.paths,fileparts(original))), yes=true; return; end
end
for i=1:numel(audit.findings)
    ref=audit.findings(i);
    if strcmp(ref.classification,'exact-file') && strcmp(winner,ref.winner) && ...
            any(strcmp(pkg.paths,fileparts(ref.other))), yes=true; return; end
end
end

function p = nf_portable_path(p, root)
% Store a checkout-owned canonical path relative to root so the installation can move.
% Keep external providers addressable at their absolute location.
if isempty(p), p = ''; return; end
p = nf_canonical(p);
if nf_under(p, root)
    if numel(p) == numel(root)
        p = '.';
    else
        p = p(numel(root)+2:end);
    end
end
end

function nf_remove_temp_file(file)
% Remove a staged settings file if configuration exits before publication.
if isfile(file), delete(file); end
end

function nf_undo_unpublished(root,tx)
% Recover a quarantine whose settings were never published. Retain a transaction
% referenced by an active runtime profile.
try
    file=nf_runtime_file(root,true);
    if isfile(file)
        saved=load(file,'config');
        if isfield(saved,'config') && isfield(saved.config,'collisionTransaction') && ...
                strcmp(saved.config.collisionTransaction,tx), return; end
    end
    nf_restore_collisions(root,tx);
catch problem
    warning('NeuroFreq:CollisionRecovery', ...
        'Inspect dependency transaction %s before retrying setup. %s',tx,problem.message);
end
end
