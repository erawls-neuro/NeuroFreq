function varargout = nf_sandbox(varargin)
% NF_SANDBOX  Copy a release function for local editing, or run that copy.
% folder = nf_sandbox() creates/returns the user sandbox directory.
% file = nf_sandbox('setutilities/nf_epoch.m') prepares a copy for editing.
% [data,...] = nf_sandbox('run','setutilities/nf_epoch.m',args...) explicitly
% invokes that .m function with the paths and arithmetic scope of nf_run.
% Relative paths retain NF's layout. Existing user copies are never replaced.
% The shared-home default can be changed with an absolute NF_SANDBOX_HOME.
%
% Use the returned working-copy path for editing. Invoke a saved copy through the
% sandbox entry point to keep the release file and the user's ordinary search path
% intact.
root=fileparts(mfilename('fullpath'));
folder=nf_deploy_sandbox_dir(root,true);
if ~nargin, varargout={folder}; return; end
runCopy=(ischar(varargin{1}) || isstring(varargin{1})) && strcmp(varargin{1},'run');
if runCopy
    if nargin<2, error('NeuroFreq:SandboxArgument','Specify the relative source path.'); end
    key=varargin{2}; args=varargin(3:end);
else
    if nargin~=1, error('NeuroFreq:SandboxArgument','Specify one relative source path.'); end
    key=varargin{1};
end
if isstring(key) && isscalar(key), key=char(key); end
if ~nf_release_path(key), error('NeuroFreq:SandboxPath','Use an NF release-relative path with forward slashes.'); end
[paths,digests]=nf_read_release_manifest(root);
index=find(strcmp(paths,key),1);
[~,name,ext]=fileparts(key);
if isempty(index) || ~any(strcmpi(ext,{'.m','.mlapp','.c','.cpp','.h','.hpp','.mm','.cl','.metal','.cu','.R','.sh','.ps1'}))
    error('NeuroFreq:SandboxSource','Not a manifest-listed editable source file: %s',key);
end
target=fullfile(folder,strrep(key,'/',filesep));
check_path(folder,key);
if runCopy
    if ~strcmp(ext,'.m') || ~isvarname(name) || ~isfile(target)
        error('NeuroFreq:SandboxRun','Prepare an editable MATLAB function before running it.');
    end
    if ~isempty(regexp(key,'(^|/)(private|[+@][^/]*)/','once'))
        error('NeuroFreq:SandboxRun','Private, package and class members must be called through their owning function or class.');
    end
    % nf_run establishes the official scope from outside any editable folder.
    % The experiment itself retains the caller's working directory for data.
    callerDir=pwd;
    if nf_under(callerDir,folder) || nf_under(callerDir,fullfile(root,'sandbox'))
        restoreDir=onCleanup(@() cd(callerDir)); %#ok<NASGU>
        cd(root);
    end
    [varargout{1:nargout}]=nf_run(@invoke,args{:});
    return
end
if isfile(target), varargout={target}; return; end
check_path(root,key);
source=fullfile(root,strrep(key,'/',filesep));
if ~isfile(source), error('NeuroFreq:SandboxSource','Release source is missing: %s',source); end
destdir=fileparts(target);
if ~isfolder(destdir)
    [ok,msg]=mkdir(destdir);
    if ~ok, error('NeuroFreq:SandboxStorage','%s',msg); end
end
% Make a complete snapshot first. The final publication does not overwrite
% an existing copy, including one published concurrently by another process.
stage=tempname(destdir);
clean=onCleanup(@() remove_stage(stage)); %#ok<NASGU>
copy_bytes(source,stage);
if ~strcmp(nf_release_sha256(stage),digests{index})
    warning('NeuroFreq:SandboxModifiedSource','Copying the existing LOCAL changes in %s into the sandbox.',key);
end
check_path(folder,key);
if exist('OCTAVE_VERSION','builtin') && ~ispc
    [code,msg]=link(stage,target); % Atomic no-replace publication on POSIX.
    if code~=0 && ~isfile(target), error('NeuroFreq:SandboxStorage','%s',msg); end
else
    a=javaObject('java.io.File',stage); b=javaObject('java.io.File',target);
    try
        opts=javaArray('java.nio.file.CopyOption',0);
        javaMethod('move','java.nio.file.Files',a.toPath(),b.toPath(),opts);
    catch problem
        if ~isfile(target), rethrow(problem); end
    end
end
check_path(folder,key);
varargout={target};

    function varargout = invoke(varargin)
    % Temporarily put the working copy on the path, verify which implementation
    % resolves, and return the number of outputs requested by the caller.
        previous=path;
        cleanup=onCleanup(@() path(previous)); %#ok<NASGU>
        runDir=pwd;
        restoreRunDir=onCleanup(@() cd(runDir)); %#ok<NASGU>
        addpath(fileparts(target),'-begin');
        % The current directory outranks the first path directory. Bind
        % the handle while physically in the selected folder, then restore
        % the caller's data directory before executing the experiment.
        cd(fileparts(target));
        handle=str2func(name); detail=functions(handle);
        cd(callerDir);
        if ~isfield(detail,'file') || isempty(detail.file) || ...
                ~strcmp(nf_canonical(detail.file),nf_canonical(target))
            error('NeuroFreq:SandboxShadow','Cannot resolve the intended sandbox file. Change out of any folder containing another %s.m.',name);
        end
        [varargout{1:nargout}]=handle(varargin{:});
    end
end

function check_path(base,key)
% Walk each component of the manifest key to reject symbolic links or paths outside
% the selected root before copying or running a file.
parts=strsplit(key,'/'); folder=base;
for i=1:numel(parts)
    folder=fullfile(folder,parts{i});
    if nf_release_link(folder) || ~nf_under(folder,base)
        error('NeuroFreq:SandboxLink','Linked or escaping sandbox/source entry: %s',folder);
    end
end
end

function remove_stage(path)
% Remove the temporary file if a copy fails before promotion to its final sandbox
% location.
if isfile(path), delete(path); end
end

function copy_bytes(source,stage)
% Open a new user-owned writable destination even if the distributed source
% is read-only. Closing these streams precedes the digest and publication.
%
% Stream the source in binary mode and check reads, writes and final flush before
% publishing a new working copy.
[src,msg]=fopen(source,'rb');
if src<0, error('NeuroFreq:SandboxSource','%s',msg); end
closeSource=onCleanup(@() fclose(src)); %#ok<NASGU>
[dst,msg]=fopen(stage,'wb');
if dst<0, error('NeuroFreq:SandboxStorage','%s',msg); end
try
    while ~feof(src)
        buf=fread(src,1024*1024,'*uint8');
        if fwrite(dst,buf,'uint8')~=numel(buf), error('NeuroFreq:SandboxStorage','Incomplete copy.'); end
    end
    [msg,err]=ferror(src);
    if err, error('NeuroFreq:SandboxSource','%s',msg); end
catch problem
    fclose(dst); rethrow(problem)
end
if fclose(dst)~=0, error('NeuroFreq:SandboxStorage','Failed to flush working copy.'); end
end
