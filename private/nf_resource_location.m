function [folder, key] = nf_resource_location(request)
% Keep per-user configuration outside the NF checkout, including shared homes.
%
% Return both the profile directory and the host key used to detect foreign
% calibration snapshots.
persistent machineKey
if isempty(machineKey)
    [rc,s] = nf_resource_command({'hostname'},3,4096);
    if rc~=0 || isempty(strtrim(s)), s = getenv('COMPUTERNAME'); end
    if isempty(strtrim(s)), s = getenv('HOSTNAME'); end
    if isempty(strtrim(s))
        error('NeuroFreq:ResourceHostname','Cannot identify this host for a machine-specific profile.');
    end
    if exist('OCTAVE_VERSION','builtin'), engine = 'octave'; else, engine = 'matlab'; end
    runtime = regexp(version,'^\d+(\.\d+)*','match','once');
    % Escape each nonportable byte. Short hyphens are separators between fields.
    host = unicode2native(strtrim(s),'UTF-8');
    parts = cell(1,numel(host));
    for i=1:numel(host)
        c=char(host(i));
        if ~isempty(regexp(c,'^[A-Za-z0-9.-]$','once')), parts{i}=c;
        else, parts{i}=sprintf('_%02x',host(i)); end
    end
    machineKey = [strjoin(parts,'') '-' computer('arch') '-' engine '-' runtime];
end
key = machineKey;
if isempty(request)
    base = getenv('NF_RESOURCE_CONFIG_HOME');
    if isempty(base), base = fullfile(prefdir,'NeuroFreq','compute'); end
    folder = fullfile(base,key);
else
    folder = request;
end
if ~ischar(folder) || isempty(regexp(folder,'^([/\\]|[A-Za-z]:[/\\])','once'))
    error('NeuroFreq:ResourceConfigPath','The resource configuration directory must be absolute.');
end
end
