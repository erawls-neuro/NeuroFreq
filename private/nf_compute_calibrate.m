function [rows,notes]=nf_compute_calibrate(devices,worker,policy,progress)
% NF_COMPUTE_CALIBRATE  Compare the production file/CLI protocol with MATLAB.
% Deterministic cases exercise both contiguous-block and strided permutations,
% real/complex single and double, and real square/rectangular matrix products.
% The median of two external executions includes startup, transfers, layout
% packing, kernel and readback. Include measured discovery/hash cost in the
% estimate used for automatic dispatch. Keep raw transport times separately.
rows=struct('id',{},'backend',{},'operation',{},'precision',{},'complex',{},'family',{}, ...
    'work',{},'dims',{},'order',{},'correct',{},'cpuSeconds',{},'seconds',{},'transportSeconds',{});
notes={};
if isempty(devices) || isempty(worker) || ~any([devices.usable]), return; end
started=tic; [~,memory]=nf_resource_host(); nf_resource_gpus('probe',policy); nf_resource_worker_key(worker);
probeSeconds=toc(started);
for d=1:numel(devices)
    gpu=devices(d);
    if ~gpu.usable || isempty(gpu.executionOps), continue; end
    for op={'permute','gemm'}
        operation=op{1};
        if ~any(strcmp(operation,gpu.executionOps)), continue; end
        for precision={'single','double'}
            kind=precision{1};
            if strcmp(operation,'gemm') && strcmp(kind,'double') && ~(gpu.fp64Known && gpu.fp64), continue; end
            failed=false;
            for cx=0:double(strcmp(operation,'permute'))
                for pattern=1:2
                    for scale=1:3
                        progress();
                        % The largest test packs up to 32 MiB complex arrays;
                        % leave room for independent host validation and I/O.
                        minimumHost=[64 192 384]*2^20;
                        if ~isfinite(memory.availableBytes) || memory.availableBytes<minimumHost(scale), continue; end
                        [a,b]=fixture(operation,kind,cx,pattern,scale);
                        if strcmp(operation,'gemm'), method='mtimes'; else, method='permute'; end
                        j=nf_compute_job(method,a,b);
                        if (isfinite(gpu.maxAllocationBytes) && j.largestBytes>gpu.maxAllocationBytes) || ...
                                (isfinite(gpu.freeBytes) && j.deviceBytes>policy.memoryFraction*gpu.freeBytes), continue; end
                        hostTimes=zeros(1,3); elapsed=zeros(1,2);
                        for k=1:numel(hostTimes)
                            started=tic;
                            if strcmp(operation,'gemm'), expected=a*b; else, expected=permute(a,b); end
                            hostTimes(k)=toc(started);
                        end
                        ok=true;
                        try
                            for k=1:numel(elapsed)
                                progress();
                                started=tic; observed=nf_compute_execute(worker,gpu.id,j,a,b);
                                elapsed(k)=toc(started);
                                ok=ok && same_bits(observed,expected);
                            end
                        catch problem
                            ok=false;
                            notes{end+1}=sprintf('External %s %s on %s: %s',operation,kind,gpu.id,problem.message); %#ok<AGROW>
                        end
                        rows(end+1)=struct('id',gpu.id,'backend',gpu.backend,'operation',operation, ...
                            'precision',kind,'complex',logical(cx),'family',j.family,'work',j.work, ...
                            'dims',j.dims,'order',j.order,'correct',ok,'cpuSeconds',median(hostTimes), ...
                            'seconds',probeSeconds+median(elapsed),'transportSeconds',median(elapsed)); %#ok<AGROW>
                        if ~ok
                            % A failing layout implementation disqualifies
                            % this device/primitive/precision on subsequent
                            % use, including earlier successful layouts.
                            mask=strcmp({rows.id},gpu.id) & strcmp({rows.operation},operation) & strcmp({rows.precision},kind);
                            [rows(mask).correct]=deal(false);
                            failed=true;
                            notes{end+1}=sprintf('Disabled external %s %s on %s after a failed production fixture.',operation,kind,gpu.id); %#ok<AGROW>
                            break
                        end
                    end
                    if failed, break; end
                end
                if failed, break; end
            end
        end
    end
end
end

function [a,b]=fixture(op,kind,cx,pattern,scale)
% Asymmetric layout values catch axis swaps. Signed zero, subnormals, infinities
% and NaN payloads check that the transport and kernel copy complete elements.
if strcmp(op,'permute')
    shapes={[32 64 8],[64 512 32],[128 512 32]}; dims=shapes{scale};
    a=reshape(cast(mod(0:prod(dims)-1,1009),kind),dims);
    if strcmp(kind,'single')
        words=uint32(hex2dec({'80000000';'00000001';'7fc00035';'ff800000'}));
    else
        words=bitor(bitshift(uint64(hex2dec({'80000000';'00000000';'7ff80000';'fff00000'})),32),uint64([0;1;53;0]));
    end
    a(1:4)=typecast(words,kind);
    if cx, a=complex(a,circshift(a,3,1)); end
    if pattern==1, b=[2 1 3]; else, b=[1 3 2]; end
else
    if pattern==1, sizes={[32 32 32],[256 256 256],[1024 1024 1024]}; else, sizes={[16 32 64],[128 256 512],[256 768 1536]}; end
    s=sizes{scale}; m=s(1); n=s(2); k=s(3);
    % Bounded dyadic products and sums are exact in both tested precisions.
    a=reshape(cast((mod(0:m*k-1,17)-8)/8,kind),m,k);
    b=reshape(cast((mod(0:k*n-1,13)-6)/8,kind),k,n);
end
end

function ok=same_bits(a,b)
% Compare real and imaginary storage separately, preserving signed zeros and
% NaN payloads. MATLAB does not expose complex storage to typecast directly.
ok=strcmp(class(a),class(b)) && isequal(size(a),size(b)) && isreal(a)==isreal(b) && ...
    isequal(typecast(real(a(:)),'uint8'),typecast(real(b(:)),'uint8'));
if ok && ~isreal(b), ok=isequal(typecast(imag(a(:)),'uint8'),typecast(imag(b(:)),'uint8')); end
end
