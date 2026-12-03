function [rows,notes]=nf_compute_permute_calibrate(g,gateway,policy,progress,probeSeconds,hostFree,refresh)
% NF_COMPUTE_PERMUTE_CALIBRATE  Time exact host-to-host copies at representative EEG shapes.
% Each row describes input extents and output-to-input axes. Check headroom
% before constructing an input, reference and comparison. A local settings
% script can add shapes that reflect the user's channel/time/trial layout.
rows=struct([]); notes={};
if nargin<7, refresh=[]; end
if ~any(strcmp('permute',g.executionOps)), return; end
cases={[256 256],[2 1];[32 512 32],[2 1 3];[8 32 128 8],[2 3 1 4]};
extra=nf_resource_value(policy,'extraPermuteCases',cell(0,2));
if ~isempty(extra), cases=[cases;extra]; end
seen={};
for j=1:size(cases,1)
    dims=cases{j,1}; order=cases{j,2};
    if ~isnumeric(dims) || ~isreal(dims) || ~isvector(dims) || ~isnumeric(order) || ~isreal(order) || ~isvector(order), continue; end
    dims=double(dims(:)'); order=double(order(:)'); rank=numel(dims);
    if rank<2 || rank>32 || any(~isfinite(dims) | dims<1 | dims~=fix(dims)) || ...
            ~isequal(sort(order),1:rank) || prod(dims)>flintmax/16, continue; end
    key=sprintf('%d,',[dims 0 order]);
    if any(strcmp(seen,key)), continue; end
    seen{end+1}=key; %#ok<AGROW>
    for kind={'single','double'}
        progress();
        precision=kind{1};
        if strcmp(precision,'double') && ~(g.fp64Known && g.fp64), continue; end
        width=4+4*strcmp(precision,'double'); bytes=prod(dims)*width;
        % Input generation uses one bounded tile. The measured call may hold
        % input, reference, result, and arrays used to check numerical parity.
        cpuFootprint=8*bytes+1024*1024;
        if nf_compute_host_staging(g), cpuFootprint=cpuFootprint+2*bytes; end
        available=hostFree; current=g;
        if j>3
            % Site shapes can be much larger than the built-in cases. Re-read
            % both memory pools before allocating an empirical test array.
            if isempty(refresh)
                [~,memory]=nf_resource_host(); live=gateway('probe');
            else
                [host,live]=refresh(); memory=host.memory;
            end
            k=find(strcmp(g.id,{live.id}));
            if numel(k)~=1 || ~nf_compute_same_gpu(struct('providers',g),live(k)), continue; end
            current=live(k); available=memory.availableBytes;
        end
        cap=nf_resource_gpu_capacity(current,available,2*bytes,cpuFootprint,bytes,policy.memoryFraction);
        if ~strcmp(cap.status,'fits'), continue; end
        a=zeros(dims,precision); n=numel(a);
        for first=1:32768:n
            idx=first:min(n,first+32767);
            % Vary every axis, retain signed values, and use no caller RNG.
            a(idx)=cast(mod(idx*37+floor(idx/97),8191)-4095,precision);
        end
        [row,note]=nf_compute_measure_case(g,gateway,policy,progress,probeSeconds,available,'permute',{a,order});
        if ~isempty(row), rows=[rows,row]; end %#ok<AGROW>
        if ~isempty(note), notes{end+1}=note; end %#ok<AGROW>
    end
end
end
