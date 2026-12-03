function report = nf_init(varargin)
% NF_INIT  Initialize a NeuroFreq installation and describe its current state.
%   s = nf_init();                     % full, offline release verification
%   s = nf_init('ConfigDir',folder);    % exact machine-profile directory
%   s = nf_init('RetryNative',true);   % retry a prior compiler failure
%   s = nf_init('session');            % nf_run's session entry point
%
% nf_install calls this after selecting providers and publishing their paths.
% A direct call always rechecks the release, available add-ons and NF MEX
% kernels. Within a session nf_run checks active program bytes and names
% before reusing the full release report. Resource policy and visibility
% are refreshed and cached native binaries are revalidated.
%
% Fields include integrity, addons, features, collisions, native, resources,
% and sandbox. ready indicates that official NF code can be dispatched.
% availability of optional packages and compiled kernels is reported separately.
%
% The returned report identifies the provider selection, release integrity, sandbox
% location and native build state for this initialization. Inspect the resource paths
% in the report to locate the editable machine policy and scheduler fragments.
persistent cachedReport cachedProviders cachedProfile
session = ~isempty(varargin) && (ischar(varargin{1}) || (isstring(varargin{1}) && isscalar(varargin{1}))) ...
    && strcmpi(varargin{1},'session');
if session, varargin(1)=[]; end
p=inputParser;
addParameter(p,'ConfigDir','',@(s) ischar(s) || (isstring(s) && isscalar(s)));
addParameter(p,'RetryNative',false,@(s) islogical(s) && isscalar(s));
parse(p,varargin{:});
root=fileparts(mfilename('fullpath'));
requested=char(p.Results.ConfigDir);
homes={getenv('NF_RESOURCE_CONFIG_HOME'),getenv('NF_SANDBOX_HOME')};
% nf_run enters through the session path. Keep an explicitly initialized
% profile for later scientific calls, including CPU-only reference runs.
% A change of configuration or sandbox home starts a new context.
if session && isempty(requested) && ~isempty(cachedProfile) && isequal(homes,cachedProfile(2:3))
    requested=cachedProfile{1};
end
profileKey=[{requested} homes];
[providers,chosenFile,providerFile]=nf_runtime_config(root);
reuse=session && ~isempty(cachedReport) && isequal(profileKey,cachedProfile) && strcmp(root,cachedReport.root) && ...
    cachedReport.ready && isequaln(providers,cachedProviders) && ...
    isfile(fullfile(root,'private','nf_deploy_runtime_matches.m')) && ...
    nf_deploy_runtime_matches(root,cachedReport.integrity.manifestDigest);
if reuse
    report=cachedReport;
else
    integrity=nf_deploy_integrity(root);
    blocked=nf_deploy_blockers(integrity);
    report=struct('root',root,'providerFile',providerFile,'configured',~isempty(chosenFile), ...
        'integrity',integrity,'blockingFiles',{blocked},'ready',integrity.verified && isempty(blocked), ...
        'sandbox','','addons',{integrity.addons},'features',{{}},'collisions',struct(), ...
        'vendorMex',struct([]),'dependencyComplete',false, ...
        'native',struct(),'nativeDirs',{{}},'nativePolicy',struct(),'resources',struct());
    if isfield(providers,'features'), report.features=providers.features; end
    if isfield(providers,'dependencyComplete') && providers.dependencyComplete && ...
            isfield(integrity.addons.catalog,'available') && ~isempty(integrity.addons.eeglabRoot)
        report.dependencyComplete=isfile(fullfile(integrity.addons.eeglabRoot,'eeglab.m')) && ...
            all([integrity.addons.catalog.available]);
    end
    if isfield(providers,'collisionTransaction')
        report.collisions=struct('transaction',providers.collisionTransaction, ...
            'excludedPaths',{providers.collisionExcluded},'file',providerFile);
    end
    if report.ready
        report.sandbox=nf_sandbox();
        report.vendorMex=nf_deploy_addon_mex(root,providers);
    end
end
report.releaseCheckReused=reuse;
if report.ready
    profile=nf_resource_location(requested);
    report.resources=nf_resources('ConfigDir',profile);
    installed=[];
    if isfield(providers,'native'), installed=providers.native; end
    changed=[report.integrity.modified(:);report.integrity.missing(:); ...
        report.integrity.added(:);report.integrity.unsafe(:)];
    [report.native,report.nativeDirs,report.nativePolicy]=nf_deploy_native( ...
        root,profile,installed,changed,p.Results.RetryNative,true);
else
    % Leave the working tree and any existing profile alone. The diagnostic
    % report remains available even when a startup script or source changed.
    if ~session
        warning('NeuroFreq:ReleaseDrift','%s',nf_deploy_diagnostic(report));
    end
end
cachedReport=report; cachedProviders=providers; cachedProfile=profileKey;
if ~session && nargout==0
    fprintf('NeuroFreq at %s\n',root);
    fprintf('Release files checked: %d. Dispatch ready: %d.\n',report.integrity.checkedCount,report.ready);
    if report.ready
        if isfield(report.addons.catalog,'available')
            fprintf('Catalog providers available: %d of %d.\n',sum([report.addons.catalog.available]),numel(report.addons.catalog));
        end
        fprintf('NF MEX kernels ready: %d of %d (%s).\n',report.native.ready,report.native.total,report.native.mode);
        fprintf('Local settings: %s\n',report.resources.settingsFile);
        fprintf('Slurm node: %s\nGPU resources: %s\n',report.resources.slurmFile,report.resources.gresFile);
        fprintf('Sandbox: %s\n',report.sandbox);
    end
end
end
