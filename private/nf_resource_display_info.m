function devices=nf_resource_display_info(platform,raw)
% Parse the native macOS or Windows display-management JSON inventory.
%
% Return normalized inventory records for display adapters. Missing properties stay
% unknown for consumers that need verified capacity or precision support.
blank=nf_resource_gpu_record(); devices=blank([]);
try, rows=jsondecode(raw); catch, return, end
if strcmp(platform,'macos')
    if ~isstruct(rows) || ~isfield(rows,'SPDisplaysDataType'), return, end
    rows=rows.SPDisplaysDataType;
end
for i=1:numel(rows)
    if iscell(rows), r=rows{i}; else, r=rows(i); end
    if ~isstruct(r), continue, end
    d=blank; d.backend='management';
    if strcmp(platform,'windows')
        d.name=txt(r,'Name'); d.vendor=txt(r,'AdapterCompatibility');
        uid=txt(r,'PNPDeviceID'); if isempty(uid), continue, end
        d.id=['pnp-' lower(uid)]; d.driver=txt(r,'DriverVersion'); d.managementDriver=d.driver;
        d.processorName=txt(r,'VideoProcessor'); d.platform='Windows CIM';
    elseif strcmp(platform,'macos')
        d.name=txt(r,'sppci_model'); if isempty(d.name), d.name=txt(r,'x_name'); end
        if isempty(d.name), d.name=txt(r,'_name'); end
        d.vendor=txt(r,'spdisplays_vendor'); d.platform='macOS system_profiler'; d.id=sprintf('display-%d',i);
        if ~isempty(regexpi(d.name,'^Apple M[1-9][0-9]*(?: (?:Pro|Max|Ultra))?$','once'))
            % The marketing name is observed. The specific GPU core count can
            % differ even between Macs bearing the same SoC family name.
            d.vendor='Apple'; d.architecture=d.name; d.memoryDomain='shared';
            if isfield(r,'sppci_cores')
                x=r.sppci_cores;
                if ischar(x) && ~isempty(regexp(strtrim(x),'^[0-9]+$','once')), x=str2double(x); end
                if isnumeric(x) && isscalar(x) && isfinite(x) && x>0 && fix(x)==x, d.appleGPUCores=double(x); end
            end
        end
        mem=txt(r,'spdisplays_vram'); parts=regexpi(mem,'^([\d.]+)\s*(MB|GB)$','tokens','once');
        if ~isempty(parts) && ~strcmp(d.memoryDomain,'shared')
            bytes=2^20; if strcmpi(parts{2},'GB'), bytes=2^30; end
            d.totalBytes=str2double(parts{1})*bytes;
        end
    else, return
    end
    devices(end+1)=d; %#ok<AGROW>
end
end

function out=txt(s,k)
% Retrieve a trimmed text property from an OS display record, preserving an empty
% result for absent or non-text values.
out=''; if isfield(s,k) && ischar(s.(k)), out=strtrim(s.(k)); end
end
