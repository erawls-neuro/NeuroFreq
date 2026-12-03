function test_nf_deployment_end_to_end(releaseRoot, mirrorDownloads)
% TEST_NF_DEPLOYMENT_END_TO_END  Exercise the public installer, startup and runner.
% By default use the checkout containing this test. An explicit releaseRoot
% can point to a staged export containing tools/nf_make_release_manifest.m.
% The test copies its inputs, builds a fixture manifest before any user edits,
% and selects local dependencies only. Set a second argument to true to
% instead exercise acquisition of every catalog entry from generated ZIPs.
%
% The local-provider path checks scoped execution, sandbox isolation and release
% drift. The mirror acquisition path verifies the complete download sequence and
% selected catalog providers.
if nargin<2, mirrorDownloads=false; end
if nargin<1, releaseRoot=fileparts(fileparts(mfilename('fullpath'))); end
if ~isfile(fullfile(releaseRoot,'nf_init.m'))
    error('NeuroFreq:DeploymentTestInput','Pass the path to a complete NF review release.');
end
originalPath=path;
originalDirectory=pwd;
vars={'NF_RESOURCE_CONFIG_HOME','NF_RESOURCE_GPU_WORKER','NF_SANDBOX_HOME','NF_QA_MIRROR'};
oldEnv=cellfun(@getenv,vars,'UniformOutput',false);
work=tempname;
mkdir(work);
cleanup=onCleanup(@() finish(work,originalDirectory,originalPath,vars,oldEnv)); %#ok<NASGU>
root=fullfile(work,'NeuroFreq');
mkdir(root);
% Copy only distribution inputs and omit any production checkout metadata,
% third-party dependency cache, quarantine, or prior user sandbox.
copyDistribution(releaseRoot,root);
setenv('NF_RESOURCE_CONFIG_HOME',fullfile(work,'user-config'));
setenv('NF_RESOURCE_GPU_WORKER',fullfile(work,'missing-optional-worker'));
setenv('NF_SANDBOX_HOME',fullfile(work,'sandbox'));
cd(work);
clear nf_init nf_resources nf_sandbox nf_run nf_install
addpath(root,'-begin');
addpath(fullfile(root,'tools'),'-begin');
sourceRelative='setutilities/nf_deployment_fixture.m';
source=fullfile(root,'setutilities','nf_deployment_fixture.m');
writeText(source,sprintf('function y = nf_deployment_fixture(x)\ny = x+1;\nend\n'));
if mirrorDownloads
    makeMirror(root,work);
end
nf_make_release_manifest(root);
rmpath(fullfile(root,'tools'));
assert(isfile(fullfile(root,'nf_release_manifest.tsv')));
if mirrorDownloads
    mirror=load(fullfile(work,'mirror.mat'));
    fresh=nf_install('Repository','local','Dependencies','all','Native','off','SavePath',false);
    assert(fresh.configured && fresh.dependencyComplete && fresh.initialization.integrity.ok);
    assert(all([fresh.initialization.addons.catalog.available]));
    calls=strsplit(strtrim(fileread(fullfile(work,'downloads.log'))),sprintf('\n'));
    assert(isempty(setxor(calls,mirror.urls)) && numel(calls)==numel(mirror.urls));
    assert(size(fresh.dependencies,1)==numel(mirror.urls)-1);
    assert(all(cellfun(@(s) ~isempty(strfind(lower(s),'using')),fresh.dependencies(:,2))));
    assert(nf_run(@() fieldfun())==123);
    assert(~isempty(nf_run(@() which('eeglab'))));
    fprintf('PASS acquisition of %d dependency archives including EEGLAB, verification, activation and initialization via the all-dependencies installer.\n',numel(mirror.urls));
    return
end
% The two real catalog records resolve to complete, isolated fixture packages.
% Their shared helper has identical bytes, while their public entry points differ.
depParent=fullfile(root,'dependencies','_nf_local','packages');
providerA=fullfile(depParent,'fminsearchbnd','copy-fixture');
providerB=fullfile(depParent,'fieldfun','copy-fixture');
mkdir(providerA); mkdir(providerB);
for name={'fminsearchbnd','fminsearchcon'}
    n=name{1};
    writeText(fullfile(providerA,[n '.m']),sprintf('function x = %s()\nx = 1;\nend\n',n));
end
writeText(fullfile(providerB,'fieldfun.m'),sprintf('function x = fieldfun()\nx = 2;\nend\n'));
sharedBody=sprintf('function x = qa_deployment_shared()\nx = 37;\nend\n');
writeText(fullfile(providerA,'qa_deployment_shared.m'),sharedBody);
writeText(fullfile(providerB,'qa_deployment_shared.m'),sharedBody);
first=nf_install('Repository','local','Dependencies','existing','Native','off','SavePath',false);
assert(first.configured && isfield(first,'initialization'));
start=first.initialization;
stored=load(start.collisions.file,'collisionAudit');
assert(isequaln(stored.collisionAudit,first.collisions));
assert(start.integrity.ok && isempty(start.integrity.modified) && isempty(start.integrity.missing));
assert(~first.dependencyComplete);
active={start.addons.catalog([start.addons.catalog.available]).key};
assert(all(ismember({'fieldfun','fminsearchbnd'},active)));
cfg=start.resources;
artifacts={cfg.settingsFile,cfg.snapshotFile,cfg.slurmFile,cfg.gresFile};
assert(all(cellfun(@isfile,artifacts)));
assert(~strcmp(cfg.slurmFile,cfg.gresFile));
assert(~isempty(fileread(cfg.slurmFile)) && ~isempty(fileread(cfg.gresFile)));
if ~cfg.slurmDetails.ready
    assert(isCommentFragment(fileread(cfg.slurmFile)) && isCommentFragment(fileread(cfg.gresFile)));
end
original=readBytes(cfg.snapshotFile);
assert(nf_run('nf_deployment_fixture',7)==8);
assert(nf_run(@() qa_deployment_shared())==37);
assert(nf_run(@() fminsearchbnd())==1 && nf_run(@() fieldfun())==2);
assert(xor(isfile(fullfile(providerA,'qa_deployment_shared.m')),isfile(fullfile(providerB,'qa_deployment_shared.m'))));
assert(isfolder(fullfile(root,'dependencies','redundant')));
% Personal copies must not alter ordinary dispatch. Explicit runs must select
% the edited copy. A trailing comment preserves exact generated-file syntax.
personal=nf_sandbox(sourceRelative);
assert(isfile(personal) && ~strcmp(personal,source));
writeText(personal,sprintf('function y = nf_deployment_fixture(x)\ny = x+40;\nend\n'));
assert(nf_sandbox('run',sourceRelative,7)==47 && nf_run('nf_deployment_fixture',7)==8);
originalSlurm=fileread(cfg.slurmFile);
appendText(cfg.slurmFile,sprintf('\n# Local administrator note\n'));
appendText(cfg.settingsFile,sprintf('\npolicy.memoryFraction = 0.61;\n'));
again=nf_init();
assert(again.integrity.ok && again.resources.policy.memoryFraction==0.61);
assert(isequal(original,readBytes(cfg.snapshotFile)));
assert(strcmp(fileread(cfg.slurmFile),[originalSlurm sprintf('\n# Local administrator note\n')]));
assert(nf_run('nf_deployment_fixture',7)==8);
% The next explicit startup must detect loss of a selected third-party
% entry point, independently of the integrity of the official NF files.
entry=fullfile(providerB,'fieldfun.m');
movefile(entry,[entry '.away']);
addonLoss=nf_init();
record=addonLoss.addons.catalog(strcmp({addonLoss.addons.catalog.key},'fieldfun'));
assert(addonLoss.integrity.ok && ~record.available);
movefile([entry '.away'],entry);
% Exercise byte drift, a missing tracked source, and a
% newly added source. Keep the modified file throughout to detect any repair.
appendText(source,sprintf('%% personal tracked-file edit\n'));
% Attempt dispatch immediately, before anyone manually asks for another
% integrity scan. An already initialized session must detect the new edit.
denied=false;
try, nf_run('nf_deployment_fixture',7);
catch problem, denied=strcmp(problem.identifier,'NeuroFreq:ReleaseDrift'); end
assert(denied,'An edited official function ran inside an established session.');
added='setutilities/nf_deployment_extra.m';
writeText(fullfile(root,added),sprintf('function r = nf_deployment_extra()\nr = 1;\nend\n'));
% The newly created file is untracked. Remove a different tracked scientific
% function for the missing-source assertion.
tracked=dir(fullfile(root,'setutilities','nf_*.m'));
tracked=tracked(~ismember({tracked.name},{'nf_deployment_extra.m','nf_deployment_fixture.m'}));
assert(~isempty(tracked)); removed=['setutilities/' tracked(1).name];
delete(fullfile(root,'setutilities',tracked(1).name));
drift=nf_init();
assert(~drift.integrity.ok);
assert(any(strcmp(drift.integrity.modified,sourceRelative)));
assert(any(strcmp(drift.integrity.missing,removed)));
assert(any(strcmp(drift.integrity.added,added)));
assert(~isempty(strfind(fileread(source),'personal tracked-file edit')));
assert(isequal(original,readBytes(cfg.snapshotFile)));
assert(isfile(personal));
denied = false;
try
    nf_run('nf_deployment_fixture',7);
catch failure
    denied = strcmp(failure.identifier,'NeuroFreq:ReleaseDrift');
end
assert(denied,'A new initialization found altered official code but nf_run still executed it.');
fprintf('PASS offline install, two complete providers, exact helper quarantine, public startup, scoped analysis, sandbox execution, preserved node artifacts, and all three release drift classes.\n');
end

function makeMirror(root,work)
% Generate miniature package archives and download stubs under the disposable
% distribution. Log requested URLs to verify the installer's acquisition behavior
% offline.
private=fullfile(root,'private');
addpath(private,'-begin');
records=nf_catalog();
rmpath(private);
urls=cell(1,numel(records)+1);
archives=cell(size(urls));
rows=struct('plugin','EEGLAB','curversion','2026.0','link','https://example.invalid/eeglab.zip');
for j=1:numel(urls)
    stage=fullfile(work,sprintf('mirror-%d',j));
    bundle=fullfile(stage,'bundle'); mkdir(bundle);
    if j<=numel(records)
        d=records(j);
        urls{j}=d.url;
        for k=1:numel(d.paths), ensureFolder(fullfile(bundle,d.paths{k})); end
        for k=1:numel(d.probes)
            n=d.probes{k};
            writeText(fullfile(bundle,d.paths{1},[n '.m']), ...
                sprintf('function x = %s(varargin)\nx = 123;\nend\n',n));
        end
        for k=1:numel(d.requiredFiles)
            f=fullfile(bundle,d.requiredFiles{k}); ensureFolder(fileparts(f));
            writeText(f,sprintf('fixture %s\n',d.key));
        end
        if strcmpi(d.plugin,'GEDAI')
            writeText(fullfile(bundle,'eegplugin_GEDAI.m'), ...
                sprintf('function vers = eegplugin_GEDAI(varargin)\nvers = ''GEDAI v1.7'';\nend\n'));
        end
    else
        urls{j}=rows.link;
        for member={'eeglab.m','functions/adminfunc/eeg_checkset.m','functions/popfunc/pop_loadset.m','plugins/fixture/eegplugin_fixture.m'}
            f=fullfile(bundle,member{1}); ensureFolder(fileparts(f)); [~,n]=fileparts(f);
            writeText(f,sprintf('function x = %s(varargin)\nx = 1;\nend\n',n));
        end
        writeText(fullfile(bundle,'functions','adminfunc','eeg_getversion.m'), ...
            sprintf('function vers = eeg_getversion()\nvers = ''2026.0'';\nend\n'));
    end
    archives{j}=fullfile(work,sprintf('upstream-%d.zip',j));
    zip(archives{j},{'bundle'},stage);
end
save(fullfile(work,'mirror.mat'),'rows','urls','archives','-v7');
setenv('NF_QA_MIRROR',work);
writeText(fullfile(private,'webread.m'),sprintf(['function out = webread(url,varargin)\n' ...
    'm = load(fullfile(getenv(''NF_QA_MIRROR''),''mirror.mat''));\n' ...
    'if isempty(strfind(url,''plugin_getcountall'')), error(''QA:Network'',''Unexpected URL %%s'',url); end\n' ...
    'out=m.rows;\nend\n']));
stub=sprintf(['m=load(fullfile(getenv(''NF_QA_MIRROR''),''mirror.mat''));\n' ...
    'ix=find(strcmp(m.urls,url)); assert(isscalar(ix));\n' ...
    '[ok,msg]=copyfile(m.archives{ix},file); assert(ok,msg);\n' ...
    'fid=fopen(fullfile(getenv(''NF_QA_MIRROR''),''downloads.log''),''at''); fprintf(fid,''%%s\\n'',url); fclose(fid);\nend\n']);
writeText(fullfile(private,'urlwrite.m'),[sprintf('function file=urlwrite(url,file,varargin)\n') stub]);
writeText(fullfile(private,'websave.m'),[sprintf('function file=websave(file,url,varargin)\n') stub]);
end

function ensureFolder(name)
% Create a fixture directory on demand so nested archive paths can be populated.
if ~isfolder(name), mkdir(name); end
end

function copyDistribution(src,dst)
% Stage release inputs and omit prior dependency caches and user state before
% assembling the test-specific manifest.
entries=dir(src);
for i=1:numel(entries)
    item=entries(i).name;
    if any(strcmp(item,{'.','..','.git','dependencies','sandbox'})), continue; end
    [ok,msg]=copyfile(fullfile(src,item),fullfile(dst,item));
    assert(ok,msg);
end
if isfile(fullfile(src,'sandbox','README.md'))
    mkdir(fullfile(dst,'sandbox')); copyfile(fullfile(src,'sandbox','README.md'),fullfile(dst,'sandbox'));
end
mkdir(fullfile(dst,'dependencies'));
readme=fullfile(src,'dependencies','readme_dependencies.txt');
if isfile(readme), copyfile(readme,fullfile(dst,'dependencies')); end
end

function yes=isCommentFragment(value)
% Recognize an advisory Slurm fragment containing only blank or commented lines.
lines=regexp(strtrim(value),'\r?\n','split');
yes=all(cellfun(@(s) isempty(strtrim(s)) || strncmp(strtrim(s),'#',1),lines));
end

function data=readBytes(file)
% Read the raw published artifact so the test can compare its complete contents across
% initialization.
f=fopen(file,'rb'); assert(f>=0);
close=onCleanup(@() fclose(f)); %#ok<NASGU>
data=fread(f,Inf,'*uint8');
end

function writeText(file,value)
% Create or replace fixture source and configuration text in binary mode.
f=fopen(file,'wb'); assert(f>=0);
close=onCleanup(@() fclose(f)); %#ok<NASGU>
assert(fwrite(f,uint8(value),'uint8')==numel(value));
end

function appendText(file,value)
% Append test content without changing the existing prefix so release drift and user
% edits can be tested.
f=fopen(file,'ab'); assert(f>=0);
close=onCleanup(@() fclose(f)); %#ok<NASGU>
assert(fwrite(f,uint8(value),'uint8')==numel(value));
end

function finish(work,oldDirectory,oldPath,vars,oldEnv)
% Restore the working directory, path and environment, clear persistent entry-point
% state, and remove the staged installation.
cd(oldDirectory); path(oldPath);
for j=1:numel(vars), setenv(vars{j},oldEnv{j}); end
clear nf_init nf_resources nf_sandbox nf_run nf_install
if isfolder(work), rmdir(work,'s'); end
end
