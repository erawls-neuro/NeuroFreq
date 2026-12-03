function test_nf_deploy_sandbox()
% Run in a complete release or an assembled offline review export. Each
% copied function used below has an explicit, known calling convention.
%
% Check that editing a sandbox copy leaves the distribution intact and that invalid
% paths cannot escape the configured working directory.
api=fileparts(fileparts(mfilename('fullpath')));
prior=path; restorePath=onCleanup(@() path(prior)); %#ok<NASGU>
addpath(api);
if ~isfile(fullfile(api,'nf_release_manifest.tsv'))
    error('NeuroFreq:TestFixture','Assemble the review tree and generate its release manifest first.');
end
base=tempname; mkdir(base); tidy=onCleanup(@() rmdir(base,'s')); %#ok<NASGU>
envKeys={'NF_SANDBOX_HOME','NF_RESOURCE_CONFIG_HOME'};
previous=cellfun(@getenv,envKeys,'UniformOutput',false);
restoreEnv=onCleanup(@() reset_environment(envKeys,previous)); %#ok<NASGU>
setenv(envKeys{1},fullfile(base,'editable')); setenv(envKeys{2},fullfile(base,'resources'));
assert(strcmp(nf_sandbox(),fullfile(base,'editable')));
key='setutilities/nf_epoch.m';
target=nf_sandbox(key); assert(isfile(target));
bytes=fileread(target);
assert(isequal(bytes,fileread(fullfile(api,'setutilities','nf_epoch.m'))));
fo=fopen(target,'wt'); assert(fo>=0); fprintf(fo,'function y=nf_epoch(x)\ny=x+400;\nend\n'); fclose(fo);
modified=fileread(target); assert(strcmp(target,nf_sandbox(key)) && isequal(fileread(target),modified));
assert(isequal(fileread(fullfile(api,'setutilities','nf_epoch.m')),bytes));
before=path;
assert(nf_sandbox('run',key,20)==420 && strcmp(path,before));
assert(isempty(strfind(which('nf_epoch'),getenv(envKeys{1}))));
oldDir=pwd; returnDir=onCleanup(@() cd(oldDir)); %#ok<NASGU>
cd(fileparts(target)); scopedPath=path;
assert(nf_sandbox('run',key,22)==422 && strcmp(pwd,fileparts(target)) && strcmp(path,scopedPath));
cd(oldDir);
bad='../nf_install.m'; fails(@() nf_sandbox(bad),'NeuroFreq:SandboxPath');
if exist('OCTAVE_VERSION','builtin') && ~ispc
    mkdir(fullfile(base,'outside'));
    [err,msg]=symlink(fullfile(base,'outside'),fullfile(nf_sandbox(),'statistics')); assert(err==0,msg);
    fails(@() nf_sandbox('statistics/nf_corr_TFCE.m'),'NeuroFreq:SandboxLink');
    assert(~isfile(fullfile(base,'outside','nf_corr_TFCE.m')));
end
setenv(envKeys{1},fullfile(api,'setutilities')); fails(@() nf_sandbox(),'NeuroFreq:SandboxPath');
end

function fails(fn,id)
% Require sandbox validation to fail with the specified identifier before accepting a
% rejected path.
try, fn(); catch err, assert(strcmp(err.identifier,id),err.message); return; end
error('Expected error %s',id);
end

function reset_environment(keys,values)
% Restore each saved per-user sandbox or resource environment override after the
% fixture ends.
for i=1:numel(keys), setenv(keys{i},values{i}); end
end
