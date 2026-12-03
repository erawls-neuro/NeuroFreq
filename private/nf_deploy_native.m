function [report,dirs,allowed] = nf_deploy_native(root,profileDir,installed,blocked,retry,requireRelease,wanted)
% Verify and repair the NF-owned MEX kernels before nf_run builds its path.
% New binaries and repair state live in the user's machine/runtime profile.
% Existing installation receipts remain usable in a read-only checkout.
% BLOCKED contains release-relative changed, unexpected or missing inputs.
% RETRY explicitly retries a prior toolchain failure before its one-hour expiry.
%
% Return per-target build or fallback details, directories safe to expose, and an
% allowlist of verified binaries. A failed compiler or kernel can leave other targets
% available.
if nargin<3, installed=[]; end
if nargin<4 || isempty(blocked), blocked={}; end
if nargin<5, retry=false; end
if nargin<6, requireRelease=isfile(fullfile(root,'nf_init.m')) || isfile(fullfile(root,'nf_release_manifest.tsv')); end
mode='auto';
if isstruct(installed) && isfield(installed,'mode'), mode=installed.mode; end
if ~any(strcmp(mode,{'auto','off'})), error('NeuroFreq:NativeMode','Unknown native policy.'); end
abi=nf_native_abi();
catalog=nf_native_sources(root);
% Missing release entries still appear in the report when identified by the
% integrity scan, even though dir() can no longer enumerate their sources.
for k=1:numel(blocked)
    relative=strrep(blocked{k},'\','/');
    parts=regexp(relative,'^(phaseamplitudecoupling/hnf_phaseamplitudecoupling|timefrequency/hnf_timefrequency|native/vendor)/(hnf_[A-Za-z0-9_]+_mex)\.(c|cpp|cu)$','tokens','once');
    if ~isempty(parts) && ~any(strcmp({catalog.source},strrep(relative,'/',filesep)))
        catalog(end+1)=struct('name',parts{2},'source',strrep(relative,'/',filesep)); %#ok<AGROW>
    end
end
if nargin>=7
    % Resource-only initialization admits the gateway independently of the CPU
    % kernels. The same lock and receipts are reused by a later full nf_init.
    catalog=catalog(ismember({catalog.name},wanted));
end
targets=struct('name',{catalog.name},'source',{catalog.source},'status',repmat({''},size(catalog)), ...
    'detail',repmat({''},size(catalog)));
report=struct('abi',abi,'mode',mode,'targets',targets,'ready',0,'total',numel(catalog), ...
    'stateFile','','notes',{{}},'attempted',{{}});
allowed=struct(); dirs={};
if strcmp(mode,'off')
    for k=1:numel(targets)
        report.targets(k).status='off'; report.targets(k).detail='Disabled by installation policy.';
    end
    return
end
if isempty(catalog), return; end
if ~usejava('jvm')
    for k=1:numel(targets)
        report.targets(k).status='fallback';
        report.targets(k).detail='NF native build verification requires a JVM. The m-code provider is available.';
    end
    return
end
root=nf_canonical(root); profileDir=nf_canonical(profileDir);
key=nf_native_digest({},['NF native profile v1|' root '|' abi]);
base=fullfile(profileDir,'mex',key);
cache=fullfile(base,'generations');
legacyCache=fullfile(root,'dependencies','_nf_local','native');
report.stateFile=fullfile(base,'health.mat');
blocked=strrep(blocked,'\','/');
for k=1:numel(catalog)
    src=catalog(k).source; srcPath=fullfile(root,src);
    inputs=nf_native_inputs(srcPath);
    changed=any(ismember(strrep(cellfun(@(p) p(numel(root)+2:end),inputs,'UniformOutput',false),'\','/'),blocked));
    links=any(~cellfun(@(p) strcmp(nf_canonical(p),p),inputs));
    if ~isfile(srcPath) || changed || links || sum(strcmp({catalog.name},catalog(k).name))>1
        targets(k).status='blocked';
        targets(k).detail='Source or sibling header is missing, changed, unexpected, linked, or ambiguously named.';
    end
end

% Inspect without locking when all binaries are verified or a failed build
% is in its retry window. The OS lock covers only the repair transaction.
blank=struct('format',1,'abi',abi,'native',struct('abi',abi,'mode','auto','targets',struct([])), ...
    'failures',struct('name',{},'signature',{},'at',{},'detail',{}));
envNames={'PATH','CC','CXX','CPPFLAGS','CFLAGS','CXXFLAGS','LDFLAGS','MW_NVCC_PATH','CUDA_PATH'};
toolEnv=nf_native_digest({},strjoin(cellfun(@getenv,envNames,'UniformOutput',false),'|'));
baseline=targets;
state=read_state(report.stateFile,blank);
[targets,allowed,pending]=inspect(root,catalog,baseline,state,installed,legacyCache,cache,toolEnv,retry);
if ~isempty(pending)
    % A read-only or unavailable user cache should leave the healthy legacy
    % targets usable. Distinct ABI/checkout keys do not serialize one another.
    try
        if ~strcmp(base,nf_canonical(base))
            error('NeuroFreq:NativeCache','Native cache points outside its configured location.');
        end
        if ~isfolder(base)
            [ok,msg]=mkdir(base);
            if ~ok, error('NeuroFreq:NativeCache','Cannot create native profile: %s',msg); end
        end
        guard=lock_profile(base); %#ok<NASGU>
        state=read_state(report.stateFile,blank);
        [targets,allowed,pending]=inspect(root,catalog,baseline,state,installed,legacyCache,cache,toolEnv,retry);
        manifest=[];
        if requireRelease && ~isempty(pending)
            % The session's broader integrity scan may be cached. Validate
            % candidate bytes again before reusing a generation or compiling.
            try
                [files,hashes]=nf_read_release_manifest(root);
                manifest=struct('paths',{files},'hashes',{hashes});
                manifestProblem='';
            catch err
                manifestProblem=err.message;
            end
            for j=pending
                problem=manifestProblem;
                if isempty(problem)
                    dirName=fileparts(fullfile(root,catalog(j).source));
                    problem=nf_native_release_inputs(dirName,catalog(j).source,manifest);
                end
                if ~isempty(problem)
                    baseline(j).status='blocked'; baseline(j).detail=problem;
                end
            end
            [targets,allowed,pending]=inspect(root,catalog,baseline,state,installed,legacyCache,cache,toolEnv,retry);
        end
        if ~isempty(pending)
            requested={catalog(pending).name};
            excluded={};
            if ~isempty(state.native.targets)
                bad=ismember({state.native.targets.name},requested);
                excluded={state.native.targets(bad).binary};
            end
            [fresh,rows]=nf_native_build(root,'auto',cache,requested,excluded,manifest);
            report.attempted=requested;
            if ~isempty(state.native.targets)
                state.native.targets=state.native.targets(~ismember({state.native.targets.name},requested));
            end
            if ~isempty(fresh.targets)
                if isempty(state.native.targets), state.native.targets=fresh.targets;
                else, state.native.targets=[state.native.targets fresh.targets]; end
            end
            state.failures=state.failures(~ismember({state.failures.name},requested));
            for j=1:size(rows,1)
                if ~strcmp(rows{j,2},'fallback'), continue; end
                idx=pending(strcmp(requested,rows{j,1}));
                signature=failure_key(root,catalog(idx).source,toolEnv);
                state.failures(end+1)=struct('name',rows{j,1},'signature',signature, ...
                    'at',now,'detail',rows{j,3}); %#ok<AGROW>
            end
            save_state(report.stateFile,state);
            [targets,allowed]=inspect(root,catalog,baseline,state,installed,legacyCache,cache,toolEnv,false);
            for j=1:size(rows,1)
                idx=pending(strcmp(requested,rows{j,1}));
                if isfield(allowed,rows{j,1}), targets(idx).status=rows{j,2}; end
            end
        end
    catch failure
        report.notes={failure.message};
        for j=pending
            if ~isfield(allowed,catalog(j).name)
                targets(j).status='fallback'; targets(j).detail=failure.message;
            end
        end
    end
end
report.targets=targets;
names=fieldnames(allowed);
dirs=cellfun(@(n) fileparts(allowed.(n)),names,'UniformOutput',false).';
report.ready=numel(names);
end

function [targets,allowed,pending]=inspect(root,catalog,targets,state,installed,legacyCache,cache,envKey,retry)
% Reconcile installed and per-user build receipts with source and environment
% identities. Return only unresolved targets eligible for repair as pending indices.
allowed=struct();
if ~isempty(installed) && isstruct(installed) && all(isfield(installed,{'abi','mode','targets'})) && ~isempty(installed.targets)
    [~,allowed]=nf_native_paths(root,usable_records(installed,catalog,targets),legacyCache);
end
if ~isempty(state.native.targets)
    [~,local]=nf_native_paths(root,usable_records(state.native,catalog,targets),cache);
    names=fieldnames(local);
    for j=1:numel(names), allowed.(names{j})=local.(names{j}); end
end
pending=[];
for k=1:numel(catalog)
    item=catalog(k);
    if ~isempty(targets(k).status), continue; end
    if isfield(allowed,item.name)
        targets(k).status='verified'; targets(k).detail=allowed.(item.name); continue
    end
    fail=find(strcmp({state.failures.name},item.name),1);
    if ~retry && ~isempty(fail)
        old=state.failures(fail);
        elapsed=now-old.at;
        if elapsed>=0 && elapsed<1/24 && strcmp(old.signature,failure_key(root,item.source,envKey))
            targets(k).status='fallback'; targets(k).detail=old.detail; continue
        end
    end
    pending(end+1)=k; %#ok<AGROW>
end
end

function records=usable_records(records,catalog,targets)
% Filter stored target records against the current source catalog and decisions
% already made for this invocation.
keep=false(size(records.targets));
for k=1:numel(records.targets)
    rec=records.targets(k);
    if ~all(isfield(rec,{'name','source','sourceHash','binary','binaryHash'})), continue; end
    idx=find(strcmp({catalog.name},rec.name) & strcmp({catalog.source},rec.source));
    keep(k)=isscalar(idx) && isempty(targets(idx).status);
end
records.targets=records.targets(keep);
end

function signature=failure_key(root,relative,envKey)
% Hash the current input bytes with the build environment so a previous failure does
% not suppress retries after either changes.
try
    signature=nf_native_digest(nf_native_inputs(fullfile(root,relative)),envKey);
catch
    signature='';  % An unreadable source will be diagnosed by the next repair.
end
end

function state=read_state(file,blank)
% Load a compatible local repair record, falling back to the supplied blank state for
% missing, damaged or incompatible files.
state=blank;
if ~isfile(file), return; end
try
    x=load(file,'state'); s=x.state;
    if isscalar(s) && s.format==1 && strcmp(s.abi,blank.abi) && ...
            isstruct(s.native) && isscalar(s.native) && all(isfield(s.native,{'abi','mode','targets'})) && ...
            isstruct(s.native.targets) && (isempty(s.native.targets) || ...
            all(isfield(s.native.targets,{'name','source','sourceHash','binary','binaryHash'}))) && strcmp(s.native.abi,blank.abi) && ...
            strcmp(s.native.mode,'auto') && isstruct(s.failures) && ...
            all(isfield(s.failures,{'name','signature','at','detail'}))
        state=s;
    end
catch
    % An unreadable or old receipt is recoverable from the compiled generations.
end
end

function guard=lock_profile(base)
% Take a process-scoped Java file lock before a repair publishes shared native state.
path=fullfile(base,'repair.lock');
f=javaObject('java.io.RandomAccessFile',path,'rw');
try
    channel=f.getChannel();
    token=channel.lock(); %#ok<NASGU> % releases on channel close, including process death
    guard=onCleanup(@() f.close());
catch failure
    f.close(); rethrow(failure)
end
end

function save_state(file,state)
% Publish the new native repair state from a temporary sibling file, so other readers
% cannot observe a partially written MAT-file.
tmp=[tempname(fileparts(file)) '.mat'];
guard=onCleanup(@() remove_file(tmp)); %#ok<NASGU>
save(tmp,'state','-v7');
opts=javaArray('java.nio.file.CopyOption',2);
opts(1)=javaMethod('valueOf','java.nio.file.StandardCopyOption','REPLACE_EXISTING');
opts(2)=javaMethod('valueOf','java.nio.file.StandardCopyOption','ATOMIC_MOVE');
f=javaObject('java.io.File',tmp); t=javaObject('java.io.File',file);
javaMethod('move','java.nio.file.Files',f.toPath(),t.toPath(),opts);
end

function remove_file(file)
% Delete a temporary state file left behind before its atomic promotion.
if isfile(file), delete(file); end
end
