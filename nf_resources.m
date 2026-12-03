function [config, slurmText, gresText, details] = nf_resources(varargin)
% NF_RESOURCES  Initialize or read the local NeuroFreq compute configuration.
%   c = nf_resources();                 % execute the local startup settings
%   c = nf_resources('current');        % last initialized profile in session
%   c = nf_resources('active');         % pure lookup; [] before startup
%   [c,node,gres,info] = nf_resources();
%   c = nf_resources('ConfigDir', absoluteDirectory);
% nf_run initializes automatically. Direct .m callers can initialize here.
% NF_RESOURCE_CONFIG_HOME selects a root containing per-machine/runtime profiles.
% ConfigDir selects an exact profile directory (useful for an isolated review).
% Calibration runs when a new profile is created. The snapshot contains the
% calibration-time inventory, individual measurements, and rankings by size.
% c.liveInventory is the inventory observed at this initialization. The
% 'current' accessor returns it without starting another machine scan.
% c.slurmFile and c.gresFile name the node and device fragments saved with
% the initial inventory. c.slurmDetails describes that source. The optional
% text outputs describe the live inventory at this initialization.
%
% The persisted snapshot contains the original calibration. The returned configuration
% also includes live observations for capacity decisions. Keep host settings and
% calibration together when reviewing why a resource was selected.
persistent cachedFolder cachedConfig
% Dispatch must never start resource discovery recursively or calibrate a
% workstation merely because a low-level MATLAB function was called.
if nargin==1 && isequal(varargin{1},'active')
    config=cachedConfig;
    return
end
current = ~isempty(varargin) && strcmpi(varargin{1},'current');
if current, varargin(1)=[]; end
p=inputParser; addParameter(p,'ConfigDir','',@(x)ischar(x)||(isstring(x)&&isscalar(x)));
parse(p,varargin{:});
if current && isempty(p.Results.ConfigDir) && ~isempty(cachedFolder) && ~isempty(cachedConfig)
    folder = cachedFolder;
else
    [folder,key] = nf_resource_location(char(p.Results.ConfigDir));
end
if current && isequal(cachedFolder,folder) && ~isempty(cachedConfig)
    config = cachedConfig;
else
    settings = fullfile(folder,'nf_local_config.m');
    snapshot = fullfile(folder,'resource-profile.mat');
    slurmFile = fullfile(folder,'slurm.conf.fragment');
    gresFile = fullfile(folder,'gres.conf.fragment');
    artifacts = {settings,snapshot,slurmFile,gresFile};
    base = nf_resource_defaults(fullfile(folder,'native-cache'));
    if ~all(cellfun(@isfile,artifacts))
        [record,policy,measuredNow] = initialize(folder,key,artifacts,base);
    else
        record = read_record(snapshot,key);
        policy = startup_policy(settings,base);
        measuredNow = false;
    end
    config = record;
    if measuredNow
        config.liveInventory = record.inventory;
    else
        config.liveInventory = nf_resource_inventory(policy);
    end
    config.directory = folder;
    config.settingsFile = settings;
    config.snapshotFile = snapshot;
    config.slurmFile = slurmFile;
    config.gresFile = gresFile;
    [~,~,config.slurmDetails] = nf_resource_slurm(record.inventory);
    config.policy = policy;
    cachedFolder = folder; cachedConfig = config;
end
if nargout>1
    [slurmText,gresText,details] = nf_resource_slurm(config.liveInventory);
end
end

function [record,policy,measuredNow] = initialize(folder,key,artifacts,base)
% Reuse an existing host snapshot and execute its editable policy. On first creation,
% stage the settings, calibration and scheduler text before publishing output files.
measuredNow = false;
settings = artifacts{1}; snapshot = artifacts{2};
if ~isfolder(folder)
    [ok,msg] = mkdir(folder);
    if ~ok, error('NeuroFreq:ResourceStorage','Cannot create %s: %s',folder,msg); end
end
% The same lock covers first use, interrupted publication and backfilling
% scheduler fragments on profiles created by a previous NF version.
[guard,progress] = nf_resource_first_use(folder,artifacts); %#ok<NASGU>
hasSettings = isfile(settings); hasSnapshot = isfile(snapshot);
if hasSettings && ~hasSnapshot
    error('NeuroFreq:ResourceSnapshotMissing', ...
        'Found edited settings without their snapshot in %s. Restore resource-profile.mat or choose a new ConfigDir.',folder);
end
if all(cellfun(@isfile,artifacts))
    record = read_record(snapshot,key);
    policy = startup_policy(settings,base);
    return
end
stage = tempname(folder);
[ok,msg] = mkdir(stage);
if ~ok, error('NeuroFreq:ResourceStorage','Cannot stage settings: %s',msg); end
cleanup = onCleanup(@() rmdir(stage,'s')); %#ok<NASGU>
if hasSettings
    policy = startup_policy(settings,base);
else
    script = fullfile(stage,'nf_local_config.m');
    template = fullfile(fileparts(mfilename('fullpath')),'templates','nf_local_config.m');
    [ok,msg] = copyfile(template,script);
    if ~ok, error('NeuroFreq:ResourceStorage','Cannot stage the settings template: %s',msg); end
    policy = startup_policy(script,base);
end
if hasSnapshot
    % Interrupted after publishing the data, or an unmodified template deleted.
    % Restore only the template. A complete calibration is never repeated here.
    record = read_record(snapshot,key);
else
    progress();
    inventory = nf_resource_inventory(policy);
    calibration = nf_resource_calibrate(inventory,policy,progress);
    progress();
    % First-use calibration can build a local worker. Refresh GPU identity for
    % the saved scores without measuring a second time.
    [inventory.gpus,~,inventory.notes,inventory.gpuInventoryComplete,inventory.workerPath] = ...
        nf_resource_gpus('probe',policy);
    measuredNow = true;
    record = struct('schemaVersion',1,'machineKey',key,'createdAt',datestr(now,30), ...
        'inventory',inventory,'calibration',calibration, ...
        'rankings',{nf_resource_rankings(calibration.measurements)});
    staged = fullfile(stage,'resource-profile.mat');
    save(staged,'record','-v7');
    publish(staged,snapshot);
end
% Persist scope-appropriate scheduler text from the same snapshot as the
% timings. A job or container generates diagnostic comments. A subsequent
% job with a smaller allocation must never replace an administrator's work.
[nodeText,gresText] = nf_resource_slurm(record.inventory);
publish_fragment(stage,artifacts{3},nodeText);
publish_fragment(stage,artifacts{4},gresText);
if ~hasSettings, publish(script,settings); end
end

function publish_fragment(stage,target,contents)
% Write the complete fragment to a staged file before promotion. Preserve a fragment
% already present at the destination.
if isfile(target), return, end
[~,name,ext] = fileparts(target);
staged = fullfile(stage,[name ext]);
[fid,msg] = fopen(staged,'wb');
if fid<0, error('NeuroFreq:ResourceStorage','Cannot stage %s: %s',target,msg); end
bytes = unicode2native(contents,'UTF-8');
try
    written = fwrite(fid,bytes,'uint8');
catch err
    fclose(fid); rethrow(err);
end
status = fclose(fid);
if written~=numel(bytes) || status~=0
    error('NeuroFreq:ResourceStorage','Incomplete write for %s.',target);
end
publish(staged,target);
end

function record = read_record(snapshot,key)
% Load only the named record and reject an unfamiliar schema or machine key before
% using stored timings.
data = load(snapshot,'record');
if ~isfield(data,'record') || ~isfield(data.record,'schemaVersion') || ...
        data.record.schemaVersion~=1 || ~isfield(data.record,'machineKey') || ...
        ~strcmp(data.record.machineKey,key) || ...
        ~all(isfield(data.record,{'inventory','calibration','rankings'}))
    error('NeuroFreq:ResourceProfileMismatch','Unknown or foreign resource profile: %s',snapshot);
end
record = data.record;
end

function policy = startup_policy(settings,policy)
% A trusted per-user MATLAB script, isolated from the caller's workspace.
%
% Execute local policy overrides and validate the policy fields. Keep the profile's
% own cache directory as the anchor for derived artifacts.
cacheDir = policy.cacheDir;
% Read the edited source on each initialization. Some Octave versions cache
% a script by coarse modification time, missing two edits in the same second.
% As with run(), paths relative to the settings file resolve in its folder.
sourceText = fileread(settings);
originalFolder = pwd;
restoreFolder = onCleanup(@() cd(originalFolder)); %#ok<NASGU>
cd(fileparts(settings));
eval(sourceText);
defaults=nf_resource_defaults(cacheDir);
fields={'useAccelerators','allowNonBitwiseGemm','preferredDevice'};
for i=1:numel(fields)
    if isstruct(policy) && ~isfield(policy,fields{i}), policy.(fields{i})=defaults.(fields{i}); end
end
if ~isstruct(policy) || ~isscalar(policy) || ...
        ~all(isfield(policy,{'memoryFraction','disabledDevices','worker'})) || ...
        ~(islogical(policy.useAccelerators) && isscalar(policy.useAccelerators)) || ...
        ~(islogical(policy.allowNonBitwiseGemm) && isscalar(policy.allowNonBitwiseGemm)) || ...
        ~(ischar(policy.preferredDevice) && (isempty(policy.preferredDevice) || isrow(policy.preferredDevice))) || ...
        ~isnumeric(policy.memoryFraction) || ~isreal(policy.memoryFraction) || ...
        ~isscalar(policy.memoryFraction) || ~(policy.memoryFraction>0 && policy.memoryFraction<=1) || ...
        ~iscellstr(policy.disabledDevices) || ...
        ~(ischar(policy.worker) && (isempty(policy.worker) || isrow(policy.worker)))
    error('NeuroFreq:ResourcePolicy','Invalid CPU/GPU policy or resource settings in %s.',settings);
end
policy.cacheDir = cacheDir;
end

function publish(source,target)
% Promote a staged file to its final path and propagate the destination and error
% message if publication fails.
[ok,msg] = movefile(source,target);
if ~ok, error('NeuroFreq:ResourceStorage','Cannot publish %s: %s',target,msg); end
end
