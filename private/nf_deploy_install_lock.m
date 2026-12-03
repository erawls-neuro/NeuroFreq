function release=nf_deploy_install_lock(root)
% Serialize administrators configuring the same deployment from different
% nodes. Unlike a machine-local temp lock this file sits in the shared depot.
%
% Retain the returned cleanup handle while changing shared configuration. Contention
% is reported before either process can publish conflicting provider selections.
folder=fullfile(root,'dependencies','_nf_local');
file=fullfile(folder,'deployment.lock');
if ~strcmp(nf_canonical(file),file)
    error('NeuroFreq:InstallLock','The deployment lock resolves outside its expected path: %s.',file);
end
if ~isfolder(folder)
    [ok,msg]=mkdir(folder);
    if ~ok, error('NeuroFreq:InstallLock','Could not create the dependency depot. %s',msg); end
end
stream=javaObject('java.io.RandomAccessFile',file,'rw');
release=onCleanup(@() stream.close());
try
    handle=stream.getChannel().tryLock();
catch problem
    error('NeuroFreq:InstallLock','Could not lock the shared deployment at %s: %s',folder,problem.message);
end
if isempty(handle)
    error('NeuroFreq:InstallerBusy','Another installer is configuring the shared deployment at %s.',folder);
end
end
