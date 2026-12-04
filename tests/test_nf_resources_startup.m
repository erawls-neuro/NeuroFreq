function test_nf_resources_startup(root)
% Exercise the public startup contract without using the user's real profile.
% An optional absolute root selects a complete NF export for the nf_run test.
%
% Use a temporary profile to distinguish first-use calibration, later startup policy
% execution and preservation of user-edited artifacts.
if nargin==0, root = fileparts(fileparts(mfilename('fullpath'))); end
oldPath = path;
restorePath = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(root,'-begin');
assert(strcmp(which('nf_resources'),fullfile(root,'nf_resources.m')));
fixture = tempname; mkdir(fixture);
cleanup = onCleanup(@() rmdir(fixture,'s')); %#ok<NASGU>
vars = {'NF_RESOURCE_CONFIG_HOME','NF_RESOURCE_STARTUP_TEST_MARK'};
saved = cellfun(@getenv,vars,'UniformOutput',false);
restoreEnv = onCleanup(@() reset_env(vars,saved)); %#ok<NASGU>
setenv(vars{1},fixture); setenv(vars{2},'');
fullExport = isfile(fullfile(root,'private','nf_source_dirs.m'));
if fullExport
    % The target itself never calls the resource initializer. Discovering the
    % profile inside it therefore proves nf_run created both files first.
    assert(strcmp(which('nf_run'),fullfile(root,'nf_run.m')));
    assert(nf_run(@() published_profiles(fixture))==1);
    first = nf_resources('current');
else
    first = nf_resources();
end
assert(published_profiles(fixture)==1);
assert(strcmp(first.directory,fullfile(fixture,first.machineKey)));
assert(~isempty(first.inventory.host.name));
rows = first.calibration.measurements;
assert(any(strcmp({rows.id},'cpu') & [rows.correct]) && ~isempty(first.rankings));
snapshot = bytes(first.snapshotFile);
original = bytes(first.settingsFile);
assert(~isempty(snapshot) && isequal(original,bytes(fullfile(root,'templates','nf_local_config.m'))));
assert(first.policy.memoryFraction==0.80);
% The local profile publishes only the editable script and measurement data.
files=dir(first.directory); files=files(~[files.isdir]);
assert(isequal(sort({files.name}),sort({'nf_local_config.m','resource-profile.mat'})));
assert(nargout('nf_resources')==1 && nargout('nf_resource_inventory')==1);
% Older snapshots may carry descriptive extras. Reading uses the current
% local schema while leaving the original on-disk snapshot intact.
data=load(first.snapshotFile,'record'); record=data.record;
record.legacyExtra=true; record.inventory.legacyExtra=true;
for part={'host','cpu','memory'}
    record.inventory.(part{1}).legacyExtra=true;
end
save(first.snapshotFile,'record','-v7'); snapshot=bytes(first.snapshotFile);
again = nf_resources();
assert(~isfield(again,'legacyExtra') && ~isfield(again.inventory,'legacyExtra'));
for part={'host','cpu','memory'}
    assert(~isfield(again.inventory.(part{1}),'legacyExtra'));
end
assert(isequaln(again.calibration,first.calibration) && isequaln(again.rankings,first.rankings));
assert(isequal(bytes(first.snapshotFile),snapshot) && isequal(bytes(first.settingsFile),original));

% A real user script can alter values and execute code at every startup.
append = sprintf(['\npolicy.memoryFraction = 0.37;\npolicy.disabledDevices = {''cpu''};\n' ...
    'setenv(''NF_RESOURCE_STARTUP_TEST_MARK'',[getenv(''NF_RESOURCE_STARTUP_TEST_MARK'') ''x'']);\n']);
write(first.settingsFile,uint8(append),'ab');
edited = bytes(first.settingsFile);
old = nf_resources('current');
assert(old.policy.memoryFraction==0.80 && isempty(getenv(vars{2})));
if fullExport
    effective = nf_run(@() nf_resources('current'));
else
    effective = nf_resources();
end
assert(effective.policy.memoryFraction==0.37 && isequal(effective.policy.disabledDevices,{'cpu'}));
assert(strcmp(getenv(vars{2}),'x') && isequal(bytes(first.settingsFile),edited));
cached = nf_resources('current','ConfigDir',first.directory);
assert(isequaln(cached,effective) && strcmp(getenv(vars{2}),'x'));
explicit = nf_resources('ConfigDir',first.directory);
assert(isequaln(explicit.calibration,effective.calibration));
assert(isequaln(explicit.policy,effective.policy) && strcmp(getenv(vars{2}),'xx'));
assert(isequal(bytes(first.snapshotFile),snapshot));

% Recreate the on-disk state after the snapshot was published and before
% the template was published, once the initializing writer has released its lock.
delete(first.settingsFile);
clear nf_resources
recovered = nf_resources();
assert(recovered.policy.memoryFraction==0.80 && isempty(recovered.policy.disabledDevices));
assert(strcmp(getenv(vars{2}),'xx'));
assert(isequaln(recovered.calibration,first.calibration));
assert(isequal(bytes(first.snapshotFile),snapshot) && isequal(bytes(first.settingsFile),original));

% Losing the snapshot must preserve user edits and report a repairable error.
write(first.settingsFile,edited,'wb'); delete(first.snapshotFile);
clear nf_resources
observed = '';
try
    nf_resources();
catch err
    observed = err.identifier;
end
assert(strcmp(observed,'NeuroFreq:ResourceSnapshotMissing'));
assert(isequal(bytes(first.settingsFile),edited) && ~isfile(first.snapshotFile));
assert(strcmp(getenv(vars{2}),'xx'));
if fullExport
    % An explicit profile target may be called through nf_run even when a
    % different, default profile requires repair. Run the target only once.
    isolated = fullfile(fixture,'explicit-profile');
    separate = nf_run('nf_resources','ConfigDir',isolated);
    assert(strcmp(separate.directory,isolated) && isfile(separate.settingsFile));
    active = nf_resources('current');
    assert(isequaln(active,separate));
    % An nf_init-selected profile must apply to subsequent nf_run calls even
    % when the default profile enables accelerators.
    if isfile(fullfile(root,'nf_init.m'))
        custom=nf_init('ConfigDir',isolated);
        f=fopen(custom.resources.settingsFile,'at'); assert(f>=0);
        fprintf(f,'\npolicy.useAccelerators = false;\n'); fclose(f);
        assert(~nf_run(@() nf_compute('enabled')));
        currentProfile=nf_resources('current'); assert(strcmp(currentProfile.directory,isolated));
    end
end
end

function count = published_profiles(parent)
% Count the host profile artifacts that were actually published under the temporary
% parent.
count = 0;
listing = dir(parent);
for i = 1:numel(listing)
    if ~listing(i).isdir || any(strcmp(listing(i).name,{'.','..'})), continue; end
    folder = fullfile(parent,listing(i).name);
    if isfile(fullfile(folder,'resource-profile.mat')) && isfile(fullfile(folder,'nf_local_config.m'))
        count = count+1;
    end
end
end

function b = bytes(file)
% Read a persisted file in binary mode to detect any change between two
% initializations.
f=fopen(file,'rb'); assert(f>=0);
cleanup = onCleanup(@() fclose(f)); %#ok<NASGU>
b = fread(f,inf,'*uint8');
end

function write(file,b,mode)
% Create or append fixture bytes using the requested mode to exercise handling of
% saved local settings.
f=fopen(file,mode); assert(f>=0);
cleanup = onCleanup(@() fclose(f)); %#ok<NASGU>
assert(fwrite(f,b,'uint8')==numel(b));
end

function reset_env(keys,values)
% Restore the previous resource-profile and startup environment values after the
% startup fixture.
for i=1:numel(keys), setenv(keys{i},values{i}); end
end
