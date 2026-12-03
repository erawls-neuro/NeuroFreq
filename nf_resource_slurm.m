function [slurmText,gresText,details] = nf_resource_slurm(inventory,varargin)
% NF_RESOURCE_SLURM  Review node declarations for slurm.conf and gres.conf.
% [s,g,d] = nf_resource_slurm(inventory) returns text only. d.ready means
% that both fragments are complete candidates for administrator validation.
% A complete node missing verified Slurm type/plugin details can still
% return a commented NodeName candidate (d.hasCandidate). Restricted scans
% return diagnostics. Site resource reservations, partitions,
% GresTypes, SelectType and cgroup configuration belong to the administrator.
%
% Prefer an unrestricted on-node inventory containing host.slurmdOutput
% from slurmd -C. Options (case-insensitive name/value pairs):
%   NodeName       Scheduler alias. NodeHostname then records the scanned host.
%   SlurmdOutput   Captured slurmd -C from this host (overrides stored text).
%   AutoDetect     Site-verified nvml, nvidia, rsmi, amd, or oneapi plugin.
%   DeviceMap      Struct array with id (a reported UUID/PCI address), type
%                  (site GRES type), and files (one path or a cell of paths
%                  checked by the administrator on that specific device).
%                  Manual mappings must cover every physical device.
%   RealMemoryMiB  Site's host RAM reservation ceiling in MiB.
%   CpuOnly        Explicitly export this node without GPU GRES (default false).
%
% Example: review inventories collected separately on whole compute nodes.
%   for k = 1:numel(nodes)
%       [sc,gc,info] = nf_resource_slurm(nodes{k});
%       fprintf('%s%s',sc,gc);
%       if ~info.ready, disp(info.diagnostics); end
%   end
% Stage approved lines in the site configuration and check slurmd -G on
% each node. This function never executes slurmd or writes configuration.
%
% The two text outputs target different scheduler files. Read details.diagnostics
% alongside commented candidate lines before using a node or device declaration.
p = inputParser;
addParameter(p,'NodeName',''); addParameter(p,'SlurmdOutput','');
addParameter(p,'AutoDetect',''); addParameter(p,'DeviceMap',struct([]));
addParameter(p,'RealMemoryMiB',[]); addParameter(p,'CpuOnly',false);
parse(p,varargin{:});
o = p.Results;
host = field(inventory,'host',struct());
name = char(field(host,'name',''));
alias = char(o.NodeName);
if isempty(alias), alias = name; end
details = struct('ready',false,'node',alias,'source','inventory','hasCandidate',false,'diagnostics',{{}});
slurmText = ''; gresText = ''; draftLine = '';
try
    require(validName(name) && validName(alias),'A valid host name and a single scheduler node name are required.');
    require(isequal(field(host,'inventoryComplete',false),true) && ...
        isequal(field(host,'inAllocation',true),false), ...
        'Obtain an unrestricted whole-node scan outside any job before exporting node declarations.');
    os = char(field(host,'os',''));
    require(isempty(os) || strcmpi(os,'Linux'),'A Slurm compute-node declaration requires a Linux inventory.');
    require(isscalar(o.CpuOnly) && (isequal(o.CpuOnly,false) || isequal(o.CpuOnly,true)), ...
        'CpuOnly must be a scalar logical value.');
    raw = char(o.SlurmdOutput);
    if isempty(raw), raw = char(field(host,'slurmdOutput','')); end
    model = struct('types',{{}},'counts',[],'detector','');
    if isempty(raw)
        c = field(inventory,'cpu',struct());
        sockets = field(c,'sockets',NaN); cores = field(c,'coresPerSocket',NaN);
        threads = field(c,'threadsPerCore',NaN); logical = field(c,'logicalThreads',NaN);
        require(allWhole([sockets cores threads logical]) && sockets*cores*threads == logical ...
            && isequal(sockets*cores,double(field(c,'physicalCores',NaN))), ...
            'Incomplete or inconsistent physical CPU topology. Collect slurmd -C on this host.');
        topo = sprintf('CPUs=%d Sockets=%d CoresPerSocket=%d ThreadsPerCore=%d',logical,sockets,cores,threads);
        m = field(inventory,'memory',struct());
        ram = floor(double(field(m,'totalBytes',NaN))/2^20);
    else
        details.source = 'slurmd -C';
        [topo,ram,model,detected] = readSlurmd(raw);
        require(strcmpi(name,detected) || strcmpi(alias,detected) || ...
            ((isempty(strfind(name,'.')) || isempty(strfind(detected,'.'))) && strcmpi(shortName(name),shortName(detected))), ...
            'Captured slurmd -C node name does not match the scanned host or scheduler alias.');
    end
    require(allWhole(ram),'A positive whole-node RealMemory value is required.');
    if ~isempty(o.RealMemoryMiB)
        require(isscalar(o.RealMemoryMiB) && allWhole(o.RealMemoryMiB) && o.RealMemoryMiB<=ram, ...
            'RealMemoryMiB must be a positive integer no greater than measured host RAM in MiB.');
        ram = o.RealMemoryMiB;
    end
    prefix = ['NodeName=' alias];
    if ~strcmp(alias,name), prefix = [prefix ' NodeHostname=' name]; end
    line = sprintf('%s %s RealMemory=%d',prefix,topo,ram);
    % GPU library candidates live in inventory.providers. Slurm counts the
    % boards in inventory.gpus, including when two libraries can use one board.
    gpu = field(inventory,'gpus',struct([]));
    complete = isequal(field(inventory,'gpuInventoryComplete',false),true);
    if o.CpuOnly
        details.diagnostics{end+1} = 'CpuOnly was requested; GPU resources are excluded from this declaration.';
    elseif isempty(raw) || ~isempty(o.DeviceMap)
        require(complete,'GPU coverage is unknown. Supply a whole-node GPU inventory or explicitly request CpuOnly.');
        if isempty(raw) && isempty(o.DeviceMap) && ~isempty(gpu)
            draftLine = suggestedNode(line,gpu);
        end
        [types,counts,gresText] = mappedGpus(gpu,o.DeviceMap,char(o.AutoDetect),alias);
        if ~isempty(raw)
            require(sum(counts)==sum(model.counts),'GPU count disagrees with slurmd -C; verify the individual device mappings.');
        end
        line = appendGres(line,types,counts);
    elseif ~isempty(model.types)
        if complete
            groups = physicalGroups(gpu);
            require(numel(groups)==sum(model.counts),'Whole-node GPU count disagrees with slurmd -C; review device UUIDs and GRES.');
        end
        draftLine = appendGres(line,model.types,model.counts);
        detector = char(o.AutoDetect);
        if isempty(detector), detector = model.detector; end
        require(~isempty(detector),'Verify the Slurm autodetection method or supply a full physical DeviceMap.');
        require(isempty(model.detector) || strcmpi(detector,model.detector), ...
            'Requested autodetection conflicts with the method reported by slurmd.');
        checkDetector(detector,gpu);
        gresText = sprintf('NodeName=%s AutoDetect=%s\n',alias,lower(detector));
        line = appendGres(line,model.types,model.counts);
    elseif ~isempty(gpu)
        if complete, draftLine = suggestedNode(line,gpu); end
        require(false,'GPUs are visible but absent from slurmd -C. Verify GRES on the node or explicitly request CpuOnly.');
    else
        details.diagnostics{end+1} = 'No GPU GRES was reported by slurmd -C. Verify this matches the intended node configuration.';
    end
    details.ready = true;
    slurmText = sprintf('%s\n',line);
    if isempty(gresText), gresText = sprintf('# No GPU GRES declaration for %s.\n',alias); end
catch err
    if ~strcmp(err.identifier,'NeuroFreq:SlurmReview'), rethrow(err); end
    details.diagnostics{end+1} = err.message;
    if isempty(draftLine)
        slurmText = sprintf('# Node declaration withheld. %s\n',err.message);
    else
        details.hasCandidate = true;
        details.diagnostics{end+1} = 'Verify proposed GPU types with slurmd -C and validate each device mapping with slurmd -G.';
        slurmText = sprintf('# Review candidate. %s\n# %s\n',details.diagnostics{end},draftLine);
    end
    gresText = sprintf('# GRES declaration withheld. %s\n',err.message);
end
end

function [topo,ram,model,node] = readSlurmd(raw)
% Extract node topology, memory and GRES evidence from slurmd discovery text. Reject
% failed or contradictory discovery before deriving a declaration.
require(isempty(regexpi(raw,'(?:^|[\s:])(error:|fatal:|failed(?:[\s.:]|$)|ignoring gpu)','once')), ...
    'slurmd reported a discovery failure. Resolve the diagnostic before using this inventory.');
lines = regexp(raw,'(?m)^\s*NodeName=[^\r\n]+','match');
require(numel(lines)==1,'Expected exactly one NodeName record from slurmd -C.');
line = strtrim(lines{1}); node = token(line,'NodeName');
require(validName(node),'Invalid NodeName in slurmd -C output.');
ram = str2double(token(line,'RealMemory'));
keys = {'CPUs','Boards','SocketsPerBoard','Sockets','CoresPerSocket','ThreadsPerCore'};
vals = NaN(1,numel(keys)); parts = {};
for i=1:numel(keys)
    value = token(line,keys{i});
    if isempty(value), continue; end
    vals(i) = str2double(value);
    require(allWhole(vals(i)),'Invalid CPU topology in slurmd -C.');
    parts{end+1} = sprintf('%s=%d',keys{i},vals(i)); %#ok<AGROW>
end
require(~isnan(vals(1)) && ~isnan(vals(5)) && ~isnan(vals(6)) && ...
    xor(isnan(vals(3)),isnan(vals(4))), 'Incomplete or ambiguous topology in slurmd -C.');
if isnan(vals(2)), boards=1; else, boards=vals(2); end
socket = vals(find(~isnan(vals(3:4)),1)+2);
require(vals(1)==boards*socket*vals(5)*vals(6),'CPU count disagrees with the slurmd physical topology.');
% Only reproduce topology overrides whose meaning and exclusivity are known.
% Some builds include node-specific Parameters in their discovery record.
paramKeys = regexpi(raw,'(?:^|\s)(?:Slurmd)?Parameters(?=\s|=)','match');
if ~isempty(paramKeys)
    param = regexp(raw,'(?:^|\s)Parameters=([^\s]+)','tokens');
    require(numel(paramKeys)==1 && numel(param)==1 && ...
        any(strcmp(param{1}{1},{'l3cache_as_socket','numa_node_as_socket'})), ...
        'Unsupported or ambiguous slurmd topology Parameters. Review the complete node configuration.');
    parts{end+1}=['Parameters=' param{1}{1}];
end
topo = strjoin(parts,' ');
model = struct('types',{{}},'counts',[],'detector','');
gres = token(line,'Gres');
if isempty(gres), return; end
items = strsplit(gres,',');
for i=1:numel(items)
    bits = regexp(items{i},'^gpu:([A-Za-z0-9_][A-Za-z0-9_.-]*):([1-9][0-9]*)$','tokens','once');
    require(~isempty(bits),'Unsupported or untyped slurmd GRES record. Review its complete GRES configuration manually.');
    require(~any(strcmpi(model.types,bits{1})),'Repeated GPU type in the slurmd GRES record.');
    count = str2double(bits{2});
    require(allWhole(count),'Invalid GPU count in slurmd -C.');
    model.types{end+1}=bits{1}; model.counts(end+1)=count;
end
observed = regexp(lower(raw),'(?:^|\s)autodetect\s*=\s*([a-z0-9]+)','tokens');
if ~isempty(observed)
    a = unique(cellfun(@(x)x{1},observed,'UniformOutput',false));
    if numel(a)==1, model.detector = a{1}; else, model.detector = 'mixed'; end
end
end

function line = suggestedNode(cpuLine,gpu)
% Derive possible Slurm type substrings from physical cards' reported models.
% A commented candidate cannot enable a device on the scheduler.
%
% Combine the observed CPU node line with candidate GPU types and counts. A reported
% model is evidence for a reviewer choosing the cluster's type spelling.
[groups,keys] = physicalGroups(gpu);
types = {}; counts = [];
for i=1:numel(groups)
    rows = find(cellfun(@(x) ~isempty(intersect(x,groups{i})),keys));
    names = {};
    for r=rows
        v=lower(strtrim(char(field(gpu(r),'name',''))));
        if isempty(v) || ~isempty(regexp(v,'[\r\n]','once')), continue; end
        v=regexprep(v,'\s+','_');
        % Vendor punctuation may appear in software device labels. Use a
        % literal contained token only; sanitizing punctuation into invented
        % characters could produce a substring that Slurm cannot match.
        tokens=regexp(v,'[a-z0-9][a-z0-9_.-]*','match');
        if isempty(tokens), continue; end
        [~,k]=max(cellfun(@length,tokens)); v=regexprep(tokens{k},'_+$','');
        if isempty(regexp(v,'[a-z]','once')) || any(strcmp(v, ...
                {'unknown','unavailable','unspecified','unidentified','generic','nvidia','intel','amd','gpu','device'})) ...
                || ~isempty(regexp(v,'^(?:gpu|device|opencl_device)[_-]?[0-9]+$','once')), continue; end
        names{end+1}=v; %#ok<AGROW>
    end
    if isempty(names), line=''; return; end
    % Pick a label contained in every alias when such a model token exists.
    names=sort(unique(names)); selected=names{1};
    for j=1:numel(names)
        if all(cellfun(@(v) ~isempty(strfind(v,names{j})),names))
            selected=names{j}; break
        end
    end
    k=find(strcmp(types,selected),1);
    if isempty(k), types{end+1}=selected; counts(end+1)=1; else, counts(k)=counts(k)+1; end %#ok<AGROW>
end
line=appendGres(cpuLine,types,counts);
end

function [types,counts,gres] = mappedGpus(gpu,map,detector,node)
% Validate the administrator's device-to-type mapping against physical identities and
% detector restrictions, then build counts and per-device GRES lines.
require(isstruct(map),'DeviceMap must be a struct array.');
if isempty(gpu)
    require(isempty(map),'DeviceMap contains devices absent from the whole-node GPU inventory.');
    types = {}; counts = []; gres = ''; return
end
[groups,keys] = physicalGroups(gpu);
require(isempty(map) || numel(map)==numel(groups), ...
    'DeviceMap must contain exactly one entry per physical GPU.');
if ~isempty(map)
    require(isempty(detector),'Choose either verified device files or vendor autodetection.');
    gres = sprintf('NodeName=%s AutoDetect=off\n',node);
else
    checkDetector(detector,gpu);
    gres = sprintf('NodeName=%s AutoDetect=%s\n',node,lower(detector));
end
types = {}; counts = []; allFiles = {}; taken = false(1,numel(map));
for i=1:numel(groups)
    rows = find(cellfun(@(x) ~isempty(intersect(x,groups{i})),keys));
    if isempty(map)
        observed = cell(1,numel(rows));
        for j=1:numel(rows), observed{j}=char(field(gpu(rows(j)),'slurmType','')); end
        observed = unique(observed(~cellfun('isempty',observed)));
        require(numel(observed)==1,'A GPU lacks one verified Slurm type. Supply slurmd -C output or an explicit DeviceMap.');
        type = observed{1};
    else
        hits = find(arrayfun(@(x) any(strcmp(groups{i},idKey(field(x,'id','')))),map));
        require(numel(hits)==1 && ~taken(hits),'DeviceMap has an unknown, repeated, or missing physical ID.');
        taken(hits) = true;
        type = char(field(map(hits),'type',''));
        files = field(map(hits),'files',{});
        if ischar(files) || (isstring(files) && isscalar(files)), files = {char(files)}; end
        require(iscellstr(files) && ~isempty(files),'Each DeviceMap entry needs verified absolute device file paths.');
        require(all(cellfun(@(x) ~isempty(regexp(x,'^/dev/[A-Za-z0-9_./:-]+$','once')) && ...
            isempty(regexp(x,'[^A-Za-z0-9_./:-]','once')) && isempty(strfind(x,'..')),files)), 'Invalid verified device file path in DeviceMap.');
        require(numel(unique(files))==numel(files) && isempty(intersect(allFiles,files)), ...
            'DeviceMap assigns a device file more than once.');
        allFiles=[allFiles reshape(files,1,[])]; %#ok<AGROW>
        require(validType(type),'Invalid Slurm GPU type.');
        if numel(files)==1, prop='File'; else, prop='MultipleFiles'; end
        flags = arrayfun(@vendorFlag,gpu(rows),'UniformOutput',false);
        flags=unique(flags);
        require(numel(flags)==1 && ~isempty(flags{1}),'Physical GPU aliases must agree on their vendor.');
        flag=flags{1};
        gres = [gres sprintf('NodeName=%s Name=gpu Type=%s %s=%s Flags=%s\n', ...
            node,type,prop,strjoin(files,','),flag)]; %#ok<AGROW>
    end
    require(validType(type),'Invalid Slurm GPU type.');
    n=find(strcmp(types,type),1);
    if isempty(n), types{end+1}=type; counts(end+1)=1; else, counts(n)=counts(n)+1; end %#ok<AGROW>
end
end

function [groups,keys] = physicalGroups(gpu)
% Use verified identifiers, never the device name, backend index, or row count.
%
% Group backend records by matching stable identifiers. Ambiguous observations can
% double-count a card and therefore prevent a definitive declaration.
keys = cell(1,numel(gpu));
for i=1:numel(gpu)
    keys{i} = identity(gpu(i));
    require(~isempty(keys{i}),'GPU has no verified physical UUID or PCI address. Resolve software aliases before exporting.');
end
groups = {};
for i=1:numel(keys)
    matches = find(cellfun(@(x) ~isempty(intersect(x,keys{i})),groups));
    ids = keys{i};
    for j=matches, ids = union(ids,groups{j}); end
    require(sum(strncmp(ids,'uuid:',5))<=1 && sum(strncmp(ids,'pci:',4))<=1, ...
        'Conflicting physical GPU identities or device partitions. Review the vendor device mapping.');
    groups(matches) = []; groups{end+1} = ids; %#ok<AGROW>
end
% Disjoint identifier namespaces can describe a single card through two APIs.
for a=1:numel(groups)
    for b=a+1:numel(groups)
        shareKind = (any(strncmp(groups{a},'uuid:',5)) && any(strncmp(groups{b},'uuid:',5))) || ...
                    (any(strncmp(groups{a},'pci:',4)) && any(strncmp(groups{b},'pci:',4)));
        if ~shareKind
            ra=find(cellfun(@(x) ~isempty(intersect(x,groups{a})),keys),1);
            rb=find(cellfun(@(x) ~isempty(intersect(x,groups{b})),keys),1);
            va=vendorFlag(gpu(ra)); vb=vendorFlag(gpu(rb));
            require(~isempty(va) && ~isempty(vb) && ~strcmp(va,vb), ...
                'Cannot distinguish a UUID-only GPU from a PCI-only GPU of the same vendor. Correlate both identifiers.');
        end
    end
end
end

function keys = identity(g)
% Gather recognized UUID and PCI aliases from a single backend observation for
% physical-card matching.
keys = {};
values = {'uuid','pciBusId','physicalId','id'};
for i=1:numel(values)
    v = char(field(g,values{i},''));
    require(isempty(regexpi(v,'(^|[^a-z])mig[-:/]','once')), ...
        'MIG instances require an administrator-verified partition configuration.');
    k = idKey(v);
    if ~isempty(k), keys{end+1}=k; end %#ok<AGROW>
end
keys=unique(keys);
end

function k = idKey(v)
% Normalize accepted UUID or PCI bus identifiers to a common spelling. Return an empty
% key for arbitrary labels and backend ordinals.
k=''; if ~(ischar(v) || (isstring(v) && isscalar(v))), return; end
s = lower(char(v));
uuid=regexp(s,'^(?:gpu-|uuid:|opencl-uuid-)?([0-9a-f]{8}-?[0-9a-f]{4}-?[0-9a-f]{4}-?[0-9a-f]{4}-?[0-9a-f]{12})$','tokens','once');
if ~isempty(uuid), k=['uuid:' strrep(uuid{1},'-','')]; return; end
pci=regexp(s,'^(?:pci:)?([0-9a-f]{4,8}):([0-9a-f]{2}:[0-9a-f]{2}\.[0-7])$','tokens','once');
if ~isempty(pci), k=sprintf('pci:%04x:%s',hex2dec(pci{1}),pci{2}); end
end

function checkDetector(v,devices)
% Check requested autodetection against vendor and partition evidence before writing
% GPU declarations.
v=lower(v);
switch v
    case {'nvml','nvidia'}, expected='nvidia_gpu_env';
    case {'rsmi','amd'}, expected='amd_gpu_env';
    case 'oneapi', expected='intel_gpu_env';
    otherwise, require(false,'Supply the Slurm autodetection plugin verified on this node, or a complete DeviceMap.');
end
for i=1:numel(devices)
    actual=vendorFlag(devices(i));
    require(strcmp(actual,expected),'One requested autodetection plugin cannot confirm all observed vendors. Supply a complete DeviceMap.');
    vals={field(devices(i),'uuid',''),field(devices(i),'id','')};
    require(all(cellfun(@(x) isempty(regexpi(char(x),'(^|[^a-z])mig[-:/]','once')),vals)), ...
        'MIG instances require an administrator-verified partition configuration.');
end
end

function flag = vendorFlag(g)
% Translate the observed vendor into its Slurm GPU environment flag when recognized.
v=lower(char(field(g,'vendor','')));
if ~isempty(strfind(v,'nvidia')), flag='nvidia_gpu_env';
elseif ~isempty(strfind(v,'amd')) || ~isempty(strfind(v,'advanced micro devices')), flag='amd_gpu_env';
elseif ~isempty(strfind(v,'intel')), flag='intel_gpu_env';
else, flag=''; end
end

function line = appendGres(line,types,counts)
% Append one gpu:type:count item per grouped GPU type and retain the CPU-only line
% when there are no groups.
if isempty(types), return; end
parts=cell(size(types));
for i=1:numel(types), parts{i}=sprintf('gpu:%s:%d',types{i},counts(i)); end
line = [line ' Gres=' strjoin(parts,',')];
end

function value = field(s,key,dflt)
% Read a nonempty scalar-struct field or use the caller's fallback for missing
% discovery detail.
value=dflt;
if isstruct(s) && isscalar(s) && isfield(s,key) && ~isempty(s.(key)), value=s.(key); end
end
function result = token(line,key)
% Extract the value following a standalone key and equals sign in a slurmd record.
m=regexp(line,['(?:^|\s)' key '=([^\s]+)'],'tokens','once');
if isempty(m), result=''; else, result=m{1}; end
end
function ok = allWhole(x)
% Enforce positive integral topology/count fields within the exactly representable
% range.
ok=isnumeric(x) && ~isempty(x) && all(isfinite(x(:)) & x(:)>0 & x(:)<=flintmax & fix(x(:))==x(:));
end
function ok = validType(x)
% Restrict GRES type names to scheduler-safe tokens that can be embedded in a
% declaration.
ok=ischar(x) && isrow(x) && ~isempty(regexp(x,'^[A-Za-z0-9_]','once')) && isempty(regexp(x,'[^A-Za-z0-9_.-]','once'));
end
function ok = validName(x)
% Require a node name to start with a letter or digit as well as meeting the
% token-character rules.
ok=validType(x) && ~isempty(regexp(x,'^[A-Za-z0-9]','once'));
end
function name = shortName(name)
% Take the first DNS label when comparing local and reported node names.
name=regexp(name,'^[^.]+','match','once');
end
function require(ok,msg)
% Raise a review error carrying the failed declaration condition so the caller can
% emit an explanatory candidate.
if ~ok, error('NeuroFreq:SlurmReview','%s',msg); end
end
