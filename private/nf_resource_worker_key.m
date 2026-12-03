function [key,sourceKey] = nf_resource_worker_key(worker)
% NF_RESOURCE_WORKER_KEY  Identify the measured binary and its build inputs.
% Return an empty execution key when the executable cannot be read. The
% optional sourceKey also identifies a compiler cache before a binary exists.
%
% Cache reuse also depends on the executable and kernel inputs that generated the
% calibration.
root=fullfile(fileparts(fileparts(mfilename('fullpath'))),'native');
files={'nf_resource_gpu.cpp','nf_compute_protocol.hpp','nf_compute_metal.mm','CMakeLists.txt'};
parts=cell(size(files));
for k=1:numel(files)
    file=fullfile(root,files{k});
    if isfile(file)
        parts{k}=digest(file);
        if isempty(parts{k}), key=''; sourceKey=''; return; end
    else
        parts{k}='absent';
    end
end
sourceKey=strjoin(parts,'-');
key='';
if isempty(worker) || ~isfile(worker), return; end
binary=digest(worker);
if ~isempty(binary), key=[binary '/' sourceKey]; end
end

function result = digest(path)
% Hash the bytes at a worker or source path for comparison with persisted calibration
% evidence.
result='';
try
    result=nf_release_sha256(path);
catch
    % MATLAB -nojvm can use a system digest utility. Failure to identify the
    % actual implementation leaves its previous performance data ineligible.
    if ispc, cmd={'certutil','-hashfile',path,'SHA256'};
    elseif ismac, cmd={'shasum','-a','256',path};
    else, cmd={'sha256sum',path}; end
    [status,output]=nf_resource_command(cmd,10,4096);
    if status==0
        hits=regexp(output,'(?im)^\s*([a-f0-9]{64})(?=\s|$)','tokens','once');
        if ~isempty(hits), result=lower(hits{1}); end
    end
end
end
