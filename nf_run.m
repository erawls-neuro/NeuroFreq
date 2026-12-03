function varargout = nf_run(target, varargin)
% NF_RUN  Run a NeuroFreq function or pipeline with its selected dependencies.
%
%   [TF, settings] = nf_run('nf_tftransform', EEG, 'method', 'stft');
%   results = nf_run(@my_analysis, EEG);
%
% Use the first form when only the NeuroFreq root is on the MATLAB path.
% The second form runs an existing function that calls several NF routines
% and shares the same temporary search path across the whole analysis.
% A trailing 'arithmetic','standard' selects conventional arithmetic for the pipeline.
% An inner routine can override the enclosing mode for its own call. All
% remaining inputs and requested outputs pass through. On return or
% error, the caller gets exactly the MATLAB path they had on entry.
%
% nf_install records dependency choices under dependencies/_nf_local. Octave
% reads runtime-octave.mat if present and otherwise accepts runtime.mat.
% In Octave, installed analysis packages are loaded for this call only. To
% work with a returned table at the prompt, load its package (datatypes or
% tablicious) there first, or pass the whole pipeline to nf_run.
% Paths inside NeuroFreq can be stored relative to its root so that moving
% the toolbox does not break a local installation. Without that file, NF's
% source folders and the user's current MATLAB dependencies are available.
%
% The temporary provider scope applies to nested calls made by the target. Returned
% values and errors come from the target with the caller's original requested output
% count.

if isstring(target) && isscalar(target)
    target = char(target);
end
named = ischar(target) && isrow(target);
if named
    if ~isvarname(target) || (~strncmp(target, 'nf_', 3) && ~strcmp(target, 'nfADJUST')) || ...
            any(strcmp(target, {'nf_install', 'nf_run'}))
        error('NeuroFreq:InvalidTarget', 'Expected a public nf_ function name.');
    end
elseif ~isa(target, 'function_handle')
    error('NeuroFreq:InvalidTarget', 'Pass an NF function name or a pipeline function handle.');
end

root = fileparts(mfilename('fullpath'));
hasDeployment = isfile(fullfile(root,'nf_init.m'));
if ~hasDeployment && isfile(fullfile(root,'nf_release_manifest.tsv'))
    error('NeuroFreq:MissingStartup','Restore nf_init.m from the deployed NF release in %s.',root);
end
adminTarget = target;
if ~named, adminTarget=func2str(target); end
initializesResources = any(strcmp(adminTarget,{'nf_resources','nf_init'}));
sourceDirs = nf_source_dirs(root);
[providers,settings] = nf_runtime_config(root);
eeglabRoot = '';
providerDirs = {};
nativeDirs = {};
nativePolicy = [];
if ~isempty(settings)
    providerDirs = cellfun(@(d) nf_resolve_dir(root, d), providers.scopePaths(:)', 'UniformOutput', false);
    providerDirs = providerDirs(cellfun(@isfolder, providerDirs));
    if ~hasDeployment && isfield(providers,'native')
        % Someone may explicitly keep an incomplete checkout. Without the
        % NF policy helper no installer-managed binary should be activated.
        policyFile = fullfile(root,'hnf_mex_available.m');
        if isfile(policyFile)
            [nativeDirs,nativePolicy] = nf_native_paths(root,providers.native);
        end
    end
    if ~isempty(providers.eeglabRoot)
        eeglabRoot = nf_resolve_dir(root, providers.eeglabRoot);
        if ~isfile(fullfile(eeglabRoot, 'eeglab.m'))
            error('NeuroFreq:MissingEEGLAB', ...
                'The selected EEGLAB has moved from %s. Run nf_install again.', eeglabRoot);
        end
        providerDirs{end + 1} = eeglabRoot;
    end
end

original = path;
restore = onCleanup(@() nf_setpath(original)); %#ok<NASGU>
if exist('OCTAVE_VERSION','builtin')
    nf_octave_packages();
end
% A dormant cached copy must stay dormant even if the user previously
% added the entire NF tree using genpath. Only the selected provider
% directories below are reintroduced.
if hasDeployment, providers.sandboxRoot=nf_deploy_sandbox_dir(root,false); end
[providerDirs,priorDirs] = nf_provider_scope(root,providerDirs,strsplit(path,pathsep),providers,pwd);
if hasDeployment
    protected={fullfile(root,'sandbox'),providers.sandboxRoot};
    if any(cellfun(@(p) nf_under(pwd,p),protected))
        error('NeuroFreq:SandboxCurrentFolder','Leave the sandbox folder before calling nf_run; use nf_sandbox(''run'',...) to run an edit.');
    end
end
scope = unique([nativeDirs,sourceDirs,providerDirs,priorDirs(:)'], 'stable');
nf_setpath(strjoin(scope, pathsep));

if hasDeployment && ~initializesResources
    if ~nf_same_file(which('nf_init'),fullfile(root,'nf_init.m'))
        error('NeuroFreq:ShadowedStartup','An unrelated nf_init shadows the NF release in %s.',root);
    end
    startup=nf_init('session');
    if ~startup.ready, error('NeuroFreq:ReleaseDrift','%s',nf_deploy_diagnostic(startup)); end
    nativeDirs=startup.nativeDirs; nativePolicy=startup.nativePolicy;
    if ~isempty(nativeDirs)
        nf_setpath(strjoin(unique([nativeDirs(:)',scope],'stable'),pathsep));
    end
end

if isstruct(nativePolicy)
    % Capture the actual function handle before any pipeline changes path.
    gate = @hnf_mex_available;
    previousPolicy = gate('scope',nativePolicy);
    restorePolicy = onCleanup(@() gate('scope',previousPolicy)); %#ok<NASGU>
end

if ~isempty(eeglabRoot) && ~nf_same_file(which('eeglab'), fullfile(eeglabRoot, 'eeglab.m'))
    error('NeuroFreq:ShadowedEEGLAB', ...
        'Expected eeglab.m from %s but MATLAB found %s. Check the current folder.', ...
        eeglabRoot, which('eeglab'));
end
if named
    resolved = which(target);
    [~,name,ext] = fileparts(resolved);
    if isempty(resolved) || ~strcmp(name,target) || ~ismember(ext,{'.m','.mlapp'}) || ...
            ~any(cellfun(@(d) nf_same_file(fileparts(resolved),d),sourceDirs))
        error('NeuroFreq:UnknownFunction', ...
            'Could not resolve %s to an NF source file in %s. MATLAB found "%s".', ...
            target, root, resolved);
    end
end
% Partial installations may lack the optional resource module. In a full
% distribution, evaluate the local policy at each initialization.
if ~hasDeployment && ~initializesResources && isfile(fullfile(root,'nf_resources.m'))
    nf_resources();
end
if isfile(fullfile(root,'helpers','robustarithmetic','hnf_arithmetic_scope.m'))
    [varargin, arithmeticScope] = hnf_arithmetic_scope(varargin); %#ok<NASGU>
end
[varargout{1:nargout}] = feval(target, varargin{:});
end

function folder = nf_resolve_dir(root, folder)
% External choices are absolute paths; installer-owned choices are relative.
%
% Resolve an installer-relative directory against its NF root while retaining an
% absolute provider location.
if isempty(regexp(folder, '^([A-Za-z]:[/\\]|[/\\])', 'once'))
    folder = fullfile(root, folder);
end
folder = nf_canonical(folder);
end

function same = nf_same_file(first, second)
% Compare resolved files with the platform's case rules. An empty resolver result
% cannot identify the selected implementation.
same = false;
if isempty(first) || isempty(second), return, end
first = nf_canonical(first);
second = nf_canonical(second);
if ispc
    same = strcmpi(first, second);
else
    same = strcmp(first, second);
end
end
