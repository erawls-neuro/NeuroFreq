function test_nf_provider_deployment()
% Exercise the public runner and real installer selection code against tiny
% complete local distributions. The acquisition fixture records every request
% and provides catalog-shaped packages without contacting a network service.
%
% Give selected and embedded providers distinct entry points and verify actual
% dispatch, shadow handling and journal rollback.
base=fileparts(fileparts(mfilename('fullpath')));
prior=path; start=pwd;
cleanup=onCleanup(@() restore_environment(prior,start)); %#ok<NASGU>
stage=tempname; mkdir(stage);
remove=onCleanup(@() cleanup_stage(stage,start)); %#ok<NASGU>
root=fullfile(stage,'NeuroFreq'); mkdir(root);
copyfile(fullfile(base,'private'),fullfile(root,'private'));
for file={'nf_run.m','nf_dependency_collisions.m','nf_restore_collisions.m'}
    copyfile(fullfile(base,file{1}),root);
end
write(fullfile(root,'nf_fixture_install.m'), ...
    ['function r=nf_fixture_install(mode)' newline ...
     'r=nf_configure(fileparts(mfilename(''fullpath'')),struct(''dependencyMode'',mode,''nativeMode'',''off''));' newline 'end']);
write(fullfile(root,'private','nf_eeglab_releases.m'), ...
    ['function s=nf_eeglab_releases()' newline ...
     's=struct(''plugin'',''EEGLAB'',''curversion'',''2026.0'',''link'',''https://fixture.local/eeglab'');' newline 'end']);
% The release archive generation uses the actual catalog paths and probes.
% A test should never silently contact an upstream source.
copyfile(fullfile(base,'tests','fixtures','nf_deployment_fetch_fixture.txt'), ...
    fullfile(root,'private','nf_fetch_package.m'));
addpath(root,'-begin');
cd(stage);
managed=fullfile(root,'dependencies','_nf_local');
external=fullfile(stage,'external-HAPPE');
pipeline=fullfile(external,'scripts','pipeline_steps'); mkdir(pipeline);
for n={'happe_detectBadChans','happe_wavThresh','assessPipelineStep','calcSNR_PSNR'}
    write(fullfile(pipeline,[n{1} '.m']),['function v=' n{1} '(); v=1; end']);
end
nested=fullfile(external,'packages','vendored'); mkdir(nested);
% Deliberately put an entire EEGLAB on the user path below HAPPE.
make_eeglab(nested);
write(fullfile(nested,'nf_fixture_leak.m'),'function x=nf_fixture_leak(); x=1; end');
addpath(genpath(external),'-begin');
offline=nf_fixture_install('existing');
assert(offline.configured && ~offline.dependencyComplete && ~isfile(fullfile(stage,'fetches.txt')));
assert(strcmp(offline.addons(strcmp({offline.addons.key},'happe')).status,'available'));
assert(isempty(strfind(offline.eeglab,'Selected EEGLAB')));
assert(isempty(nf_run(@() which('nf_fixture_leak'))));
assert(~isempty(which('nf_fixture_leak'))); % Caller path was restored.
cd(nested); must_reject(@() nf_run(@() true)); cd(stage);
full=nf_fixture_install('all'); assert(full.configured && full.dependencyComplete);
assert(all([full.addons.available]));
requests=fileread(fullfile(stage,'fetches.txt'));
assert(numel(strsplit(strtrim(requests),newline))==numel(full.addons)+1);
again=nf_fixture_install('existing');
assert(again.dependencyComplete && strcmp(requests,fileread(fullfile(stage,'fetches.txt'))));
filename='runtime.mat';
if exist('OCTAVE_VERSION','builtin'), filename='runtime-octave.mat'; end
cfg=load(fullfile(managed,filename));
assert(numel(cfg.config.addons)==numel(full.addons));
assert(~isempty(nf_run(@() which('happe_detectBadChans'))));
assert(isempty(nf_run(@() which('nf_fixture_leak'))));
extra=fullfile(root,'unselected-tools'); mkdir(extra);
write(fullfile(extra,'nf_fixture_extra.m'),'function x=nf_fixture_extra(); x=1; end');
addpath(extra,'-begin');
assert(isempty(nf_run(@() which('nf_fixture_extra'))));
quarantine=fullfile(root,'dependencies','redundant','fake','files'); mkdir(quarantine);
write(fullfile(quarantine,'nf_fixture_quarantined.m'),'function x=nf_fixture_quarantined(); x=1; end');
addpath(quarantine,'-begin');
assert(isempty(nf_run(@() which('nf_fixture_quarantined'))));
cd(quarantine); must_reject(@() nf_run(@() true)); cd(stage);
% A publication error after moving an exact duplicate restores the file and
% marks that transaction restored, preserving usability of the prior plan.
addons=cfg.config.addons; ids={addons.key};
a=fullfile(root,addons(strcmp(ids,'fminsearchbnd')).paths{1},'fixtureShared.m');
b=fullfile(root,addons(strcmp(ids,'faster')).paths{1},'fixtureShared.m');
body='function out=fixtureShared(); out=42; end';
write(a,body); write(b,body);
target=fullfile(managed,filename); movefile(target,[target '.prior']); mkdir(target);
failure='';
try, nf_fixture_install('existing'); catch problem, failure=problem.message; end
assert(~isempty(failure) && isfile(a) && isfile(b));
journals=dir(fullfile(root,'dependencies','redundant','tx-*','journal.mat'));
assert(~isempty(journals));
last=load(fullfile(journals(end).folder,journals(end).name));
assert(strcmp(last.j.state,'restored'));
end

function make_eeglab(folder)
% Create only the identifying EEGLAB core layout and callable probes needed for
% deterministic provider selection.
mkdir(fullfile(folder,'functions','adminfunc'));
mkdir(fullfile(folder,'functions','popfunc'));
write(fullfile(folder,'eeglab.m'),'function x=eeglab(); x=1; end');
write(fullfile(folder,'functions','adminfunc','eeg_checkset.m'),'function x=eeg_checkset(); x=1; end');
write(fullfile(folder,'functions','popfunc','pop_loadset.m'),'function x=pop_loadset(); x=1; end');
end

function must_reject(call)
% Require the runner's conflicting-current-directory error when an inactive provider
% would win lookup.
try
    call();
catch problem
    assert(strcmp(problem.identifier,'NeuroFreq:ConflictingCurrentFolder'),problem.message); return
end
error('NeuroFreq:Test','An inactive current folder was accepted.');
end

function write(file,content)
% Add a newline to each generated MATLAB fixture and flush it before changing provider
% paths.
f=fopen(file,'wb'); assert(f>=0); c=onCleanup(@() fclose(f)); %#ok<NASGU>
fwrite(f,[content newline],'char');
end

function restore_environment(prior,start)
% Return to the prior directory and path, and clear fixture entry points cached during
% provider tests.
cd(start); path(prior); clear nf_fixture_install nf_run nf_dependency_collisions;
end

function cleanup_stage(stage,start)
% Leave the staging directory before deleting a temporary provider installation.
cd(start);
if isfolder(stage), rmdir(stage,'s'); end
end
