function [status, output] = nf_resource_command(argv, timeoutSeconds, maxBytes, artifactBytes)
% Invoke one program with separate arguments and a bounded time/output budget.
% Status 124 means timeout, 125 output overflow, and 127 unavailable.
%
% Return the process status and a bounded amount of captured text for parsing by
% resource probes.
status = 127; output = '';
if nargin<4, artifactBytes=0; end
if ~isnumeric(artifactBytes) || ~isscalar(artifactBytes) || ~isfinite(artifactBytes) || artifactBytes<0, return; end
if isempty(argv) || ~iscellstr(argv) || ~isscalar(timeoutSeconds) || ...
        ~isfinite(timeoutSeconds) || timeoutSeconds <= 0 || ~isscalar(maxBytes) || ...
        ~isfinite(maxBytes) || maxBytes < 1 || any(cellfun(@(s) any(s == 0),argv)), return, end
file = tempname;
cleanup = onCleanup(@() remove_local(file)); %#ok<NASGU>
if ~ispc
    % 'timeout' is available on GNU/Linux and via coreutils on macOS. The
    % fallback uses a bundled POSIX watchdog. Redirection bounds disk use
    % even if the child produces more than its advertised output.
    runner = fullfile(fileparts(mfilename('fullpath')),'nf_resource_bounded.sh');
    args = [{'/bin/sh',runner,num2str(ceil(timeoutSeconds)), ...
        sprintf('%.0f',max(1,ceil(max(maxBytes,artifactBytes)/512))),file},argv(:).'];
    parts = cellfun(@quote_sh,args,'UniformOutput',false);
    status = system([strjoin(parts,' ') ' 2>/dev/null']);
else
    % ProcessBuilder does not send paths or arguments through cmd.exe.
    try
        list = javaObject('java.util.ArrayList');
        for i = 1:numel(argv), list.add(javaObject('java.lang.String',argv{i})); end
        pb = javaObject('java.lang.ProcessBuilder',list);
        pb.redirectError(javaObject('java.io.File','NUL'));
        pb.redirectOutput(javaObject('java.io.File',file));
        proc = pb.start(); clockStart = tic;
        while proc.isAlive()
            info = dir(file);
            if ~isempty(info) && info.bytes > maxBytes
                proc.destroyForcibly(); status = 125; return
            end
            if toc(clockStart) >= timeoutSeconds
                proc.destroyForcibly(); status = 124; return
            end
            pause(0.04);
        end
        status = double(proc.exitValue());
    catch
        % Octave on Windows need not include a JVM. PowerShell reads the
        % argument list from a temporary file, never as shell source.
        if exist('jsonencode','builtin')==0 && exist('jsonencode','file')==0, return, end
        argsFile = tempname; cleanArgs = onCleanup(@() remove_local(argsFile)); %#ok<NASGU>
        fid = fopen(argsFile,'wb'); if fid<0, return, end
        fwrite(fid,unicode2native(jsonencode(struct('argv',{argv},'output',file, ...
            'timeout',timeoutSeconds,'maxBytes',maxBytes)),'UTF-8'),'uint8'); fclose(fid);
        script = fullfile(fileparts(mfilename('fullpath')),'nf_resource_bounded.ps1');
        if ~isempty(regexp([script argsFile],'["%\r\n!]','once')), return, end
        status = system(['powershell.exe -NoLogo -NoProfile -NonInteractive -ExecutionPolicy RemoteSigned -File "' script '" "' argsFile '" 2>NUL']);
    end
end
info = dir(file);
if isempty(info), return, end
if info.bytes > maxBytes, status=125; return, end
fid = fopen(file,'rb'); if fid<0, return, end
cleanupInput = onCleanup(@() fclose(fid)); %#ok<NASGU>
bytes = fread(fid,maxBytes,'*uint8')';
try, output = native2unicode(bytes,'UTF-8'); catch, output = char(bytes); end
end

function s = quote_sh(s)
% Quote one argument for the shell wrapper, including literal single quotes embedded
% in a path.
a=char(39); s=[a strrep(s,a,[a '"' a '"' a]) a];
end

function remove_local(file)
% Unlink a temporary command-output file after the probe completes or fails.
if exist(file,'file')==2, delete(file); end
end
