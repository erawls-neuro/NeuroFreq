function [config, slurmText, gresText, details] = nf_resources(varargin)
% NF_RESOURCES  Initialize or read the local NeuroFreq compute configuration.
%   c = nf_resources();                 % execute the local startup settings
%   c = nf_resources('current');        % last initialized profile in session
%   c = nf_resources('recalibrate');    % explicitly refresh active timings
%   c = nf_resources('active');         % pure lookup; [] before startup
%   [c,node,gres,info] = nf_resources();
%   c = nf_resources('ConfigDir', absoluteDirectory);
% nf_run initializes automatically. Direct .m callers can initialize here.
% NF_RESOURCE_CONFIG_HOME selects a root containing per-machine/runtime profiles.
% ConfigDir selects an exact profile directory (useful for an isolated review).
% Calibration runs when a new profile is created, or on an explicit
% 'recalibrate' request. Recalibration keeps user settings and Slurm fragments.
% The snapshot contains the calibration-time inventory and measurements.
% c.vendorRankings orders CPU and vendor timings by workload and precision.
% c.liveInventory is the inventory observed at this initialization. The
% 'current' accessor returns it without starting another machine scan.
% c.vendorGatewayStatus reports the local MEX build/verification outcome.
% c.slurmFile and c.gresFile name the node and device fragments saved with
% the initial inventory. c.slurmDetails describes that source. The optional
% text outputs describe the live inventory at this initialization.
%
% The persisted snapshot contains the most recent calibration. The returned configuration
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
refresh = ~isempty(varargin) && strcmpi(varargin{1},'recalibrate');
if current || refresh, varargin(1)=[]; end
p=inputParser; addParameter(p,'ConfigDir','',@(x)ischar(x)||(isstring(x)&&isscalar(x)));
parse(p,varargin{:});
if (current || refresh) && isempty(p.Results.ConfigDir) && ~isempty(cachedFolder) && ~isempty(cachedConfig)
    [folder,key]=nf_resource_location(cachedFolder);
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
    if refresh || ~all(cellfun(@isfile,artifacts))
        [record,policy,measuredNow,gatewayStatus] = initialize(folder,key,artifacts,base,refresh);
    else
        record = read_record(snapshot,key);
        policy = startup_policy(settings,base);
        gatewayStatus=prepare_gateway(folder,policy);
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
    config.vendorGatewayStatus = gatewayStatus;
    config.snapshotFile = snapshot;
    config.slurmFile = slurmFile;
    config.gresFile = gresFile;
    [~,~,config.slurmDetails] = nf_resource_slurm(nf_resource_value(record,'schedulerInventory',record.inventory));
    config.policy = policy;
    cachedFolder = folder; cachedConfig = config;
end
if nargout>1
    [slurmText,gresText,details] = nf_resource_slurm(config.liveInventory);
end
end

function [record,policy,measuredNow,gatewayStatus] = initialize(folder,key,artifacts,base,refresh)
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
[guard,progress] = nf_resource_first_use(folder,artifacts,300,refresh); %#ok<NASGU>
hasSettings = isfile(settings); hasSnapshot = isfile(snapshot);
if hasSettings && ~hasSnapshot
    error('NeuroFreq:ResourceSnapshotMissing', ...
        'Found edited settings without their snapshot in %s. Restore resource-profile.mat or choose a new ConfigDir.',folder);
end
if ~refresh && all(cellfun(@isfile,artifacts))
    record = read_record(snapshot,key);
    policy = startup_policy(settings,base);
    gatewayStatus=prepare_gateway(folder,policy);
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
gatewayStatus=prepare_gateway(folder,policy);
if hasSnapshot, record=read_record(snapshot,key); end
if ~hasSnapshot || refresh
    progress();
    inventory=nf_resource_inventory(policy);
    calibration=nf_resource_calibrate(inventory,policy,progress);
    progress();
    if ~hasSnapshot
        record=struct('schemaVersion',1,'machineKey',key,'createdAt',datestr(now,30));
    elseif ~isfield(record,'schedulerInventory')
        % Cluster administrators may already have reviewed or edited the
        % scheduler fragments. Preserve the source inventory for those files.
        record.schedulerInventory=record.inventory;
    end
    record.inventory=inventory; record.calibration=calibration;
    record.calibratedAt=datestr(now,30);
    record.rankings=nf_resource_rankings(calibration.measurements);
    record.vendorRankings=vendor_rankings(calibration.dispatch);
    staged=fullfile(stage,'resource-profile.mat');
    save(staged,'record','-v7');
    if hasSnapshot
        replace_snapshot(staged,snapshot);
    else
        publish(staged,snapshot);
    end
    measuredNow=true;
end
% Persist scope-appropriate scheduler text from the same snapshot as the
% timings. A job or container generates diagnostic comments. A subsequent
% job with a smaller allocation must never replace an administrator's work.
[nodeText,gresText] = nf_resource_slurm(nf_resource_value(record,'schedulerInventory',record.inventory));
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
fields={'useAccelerators','allowNonBitwiseGemm','allowNonBitwiseOperations','preferredDevice','extraGemmShapes', ...
    'extraFftShapes','extraFft2Shapes','extraConvShapes','extraCholSizes','extraTrsmShapes','extraSvdShapes','extraPermuteCases'};
for i=1:numel(fields)
    if isstruct(policy) && ~isfield(policy,fields{i}), policy.(fields{i})=defaults.(fields{i}); end
end
if ~isstruct(policy) || ~isscalar(policy) || ...
        ~all(isfield(policy,{'memoryFraction','disabledDevices'})) || ...
        ~(islogical(policy.useAccelerators) && isscalar(policy.useAccelerators)) || ...
        ~(islogical(policy.allowNonBitwiseOperations) && isscalar(policy.allowNonBitwiseOperations)) || ...
        ~(islogical(policy.allowNonBitwiseGemm) && isscalar(policy.allowNonBitwiseGemm)) || ...
        ~(ischar(policy.preferredDevice) && (isempty(policy.preferredDevice) || isrow(policy.preferredDevice))) || ...
        ~isnumeric(policy.memoryFraction) || ~isreal(policy.memoryFraction) || ...
        ~isscalar(policy.memoryFraction) || ~(policy.memoryFraction>0 && policy.memoryFraction<=1) || ...
        ~iscellstr(policy.disabledDevices)
    error('NeuroFreq:ResourcePolicy','Invalid CPU/GPU policy or resource settings in %s.',settings);
end
% Existing settings can still assign the retired executable field. It has
% no effect on provider discovery, calibration or execution.
if isfield(policy,'worker'), policy=rmfield(policy,'worker'); end
tables={'extraGemmShapes',3;'extraFftShapes',4;'extraFft2Shapes',5;'extraConvShapes',2;'extraCholSizes',1;'extraTrsmShapes',2;'extraSvdShapes',2};
for i=1:size(tables,1)
    field=tables{i,1}; width=tables{i,2}; shapes=policy.(field);
    if ~isnumeric(shapes) || issparse(shapes) || ~isreal(shapes) || ~ismatrix(shapes) || ...
            (~isempty(shapes) && size(shapes,2)~=width) || any(~isfinite(shapes(:))) || ...
            any(shapes(:)~=fix(shapes(:)) | shapes(:)<1 | shapes(:)>double(intmax('int32')))
        error('NeuroFreq:ResourcePolicy','%s requires rows of %d positive integer dimensions in %s.',field,width,settings);
    end
    if isempty(shapes), shapes=zeros(0,width); end
    policy.(field)=double(shapes);
end
f=policy.extraFftShapes;
if any(mod(f(:,2),f(:,3))~=0) || any(prod(policy.extraGemmShapes,2)>flintmax)
    error('NeuroFreq:ResourcePolicy','Invalid GEMM or FFT batch/stride geometry in %s.',settings);
end
if ~iscell(policy.extraPermuteCases) || size(policy.extraPermuteCases,2)~=2
    error('NeuroFreq:ResourcePolicy','extraPermuteCases must be an N-by-2 cell array in %s.',settings);
end
policy.cacheDir = cacheDir;
end

function publish(source,target)
% Promote a staged file to its final path and propagate the destination and error
% message if publication fails.
[ok,msg] = movefile(source,target);
if ~ok, error('NeuroFreq:ResourceStorage','Cannot publish %s: %s',target,msg); end
end

function status=prepare_gateway(folder,policy)
% Restore or build the verified gateway for this checkout and interpreter.
% Direct nf_resources calls use the same Native setting as nf_init. The CPU
% switch permits inventory of management devices without a backend MEX.
status='Accelerators disabled by local policy.';
if ~policy.useAccelerators, return; end
[gateway,~,status]=nf_vendor_gateway('prepare',fileparts(mfilename('fullpath')),folder,[]);
if ~isempty(gateway), status='Verified in-process vendor MEX gateway available.'; end
end

function ranks=vendor_rankings(rows)
% Rank real host-to-host CPU and library measurements at each measured M,N,K.
% Compare devices at matching precisions and identical dimensions only.
ranks=struct('operation',{},'family',{},'precision',{},'dims',{},'ids',{},'seconds',{});
for k=1:numel(rows)
    r=rows(k);
    if ~r.correct || any(arrayfun(@(v) strcmp(v.operation,r.operation) && strcmp(v.family,r.family) && strcmp(v.precision,r.precision) && isequal(v.dims,r.dims),ranks)), continue; end
    matching=rows([rows.correct] & strcmp({rows.operation},r.operation) & strcmp({rows.family},r.family) & strcmp({rows.precision},r.precision) & ...
        arrayfun(@(v) isequal(v.dims,r.dims),rows));
    ids=[{'cpu'},{matching.id}];
    [times,order]=sort([median([matching.cpuSeconds]),[matching.seconds]]);
    ranks(end+1)=struct('operation',r.operation,'family',r.family,'precision',r.precision,'dims',r.dims,'ids',{ids(order)},'seconds',times); %#ok<AGROW>
end
end

function replace_snapshot(source,target)
% Make recalibration atomic for readers sharing a home directory. A failed
% calibration or filesystem move leaves the previous profile available.
if exist('OCTAVE_VERSION','builtin') && ~ispc
    [status,message]=rename(source,target);
    if status, error('NeuroFreq:ResourceStorage','Cannot replace snapshot: %s',message); end
else
    options=javaArray('java.nio.file.CopyOption',2);
    options(1)=javaMethod('valueOf','java.nio.file.StandardCopyOption','REPLACE_EXISTING');
    options(2)=javaMethod('valueOf','java.nio.file.StandardCopyOption','ATOMIC_MOVE');
    a=javaObject('java.io.File',source); b=javaObject('java.io.File',target);
    javaMethod('move','java.nio.file.Files',a.toPath(),b.toPath(),options);
end
end
