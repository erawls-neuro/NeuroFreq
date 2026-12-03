function [rows,notes]=nf_compute_calibrate(devices,gateway,policy,progress,probeSeconds,hostFree,refresh)
% NF_COMPUTE_CALIBRATE  Qualify and time the actual in-memory GEMM adapter.
% Use host input/output in both lanes and the same working precision. The
% vendor call includes allocation, transfer, completion and output creation.
% Charge the measured live inventory check and the finite-value guards as
% production routing costs. No fixture uses the caller's random stream.
rows=struct('id',{},'backend',{},'operation',{},'precision',{},'family',{},'dims',{},'work',{}, ...
    'correct',{},'seconds',{},'cpuSeconds',{},'mexSeconds',{},'relativeBoundRatio',{});
notes={};
if nargin<7, refresh=[]; end
% M, N and K ratios distinguish square, channel-by-time and long-inner-
% dimension covariance workloads. Test comparable shapes at three sizes.
families={'square','rectangular','wide','long-inner'};
ratios=[1 1 1;1 2 4;1 32 1;1 1 32];
scales=[32 256 1024;16 128 384;8 32 128;8 32 128];
shapes=zeros(0,3); labels={};
for f=1:numel(families)
    shapes=[shapes;scales(f,:)'*ratios(f,:)]; %#ok<AGROW>
    labels=[labels,repmat(families(f),1,size(scales,2))]; %#ok<AGROW>
end
builtIn=size(shapes,1);
extra=nf_resource_value(policy,'extraGemmShapes',zeros(0,3));
for i=1:size(extra,1)
    dims=extra(i,:);
    if any(all(bsxfun(@eq,shapes,dims),2)), continue; end
    shapes(end+1,:)=dims; labels{end+1}=sprintf('site-%dx%dx%d',dims); %#ok<AGROW>
end
for d=1:numel(devices)
    g=devices(d);
    if ~g.usable || ~any(strcmp('gemm',g.executionOps)) || nf_compute_device_matches(g,policy.disabledDevices), continue; end
    for kind={'single','double'}
        precision=kind{1}; width=4+4*strcmp(precision,'double');
        if width==8 && ~(g.fp64Known && g.fp64), continue; end
        try
            progress();
            % Exact rectangular products test leading dimensions and verify small
            % mantissa bits that would disappear in a TF32/FP16 input conversion.
            x=cast(reshape(1:21,[3 7]),precision);
            x(1,1)=1+32*eps(precision); x(1,2)=-1;
            y=cast(reshape(mod(1:35,7)-3,[7 5]),precision); y(:,1)=0; y(1:2,1)=1;
            y(1,2:end)=0; % Isolate the perturbed mantissa from larger integer sums.
            cap=capacity(g,hostFree,[3 5 7],width,policy.memoryFraction);
            if ~strcmp(cap.status,'fits'), continue; end
            v=gateway('gemm',g.id,x,y,cap.budgetBytes);
            if ~isequal(x*y,v) || ~isa(v,precision)
                error('NF:compute:Precision','Exact rectangular/precision sentinel disagreed with CPU.');
            end
            for i=1:size(shapes,1)
                progress(); dims=shapes(i,:); board=g; available=hostFree;
                % An optional site fixture can be much larger than the built-in
                % tests. Obtain new evidence before allocating its host arrays.
                if i>builtIn && ~isempty(refresh)
                    [host,current]=refresh();
                    j=find(strcmp({current.id},g.id));
                    if numel(j)~=1 || ~current(j).usable || ~nf_compute_same_gpu(struct('providers',g),current(j)), continue; end
                    board=current(j); available=host.memory.availableBytes;
                end
                cap=capacity(board,available,dims,width,policy.memoryFraction);
                if ~strcmp(cap.status,'fits'), continue; end
                [cpuSec,deviceSec,adapterSec,ratio]=measure(gateway,g.id,dims,precision,cap.budgetBytes,progress);
                ok=isfinite(ratio) && ratio<=1;
                rows(end+1)=struct('id',g.id,'backend',g.backend,'operation','gemm', ...
                    'precision',precision,'family',labels{i},'dims',dims,'work',prod(dims), ...
                    'correct',ok,'seconds',deviceSec+probeSeconds,'cpuSeconds',cpuSec, ...
                    'mexSeconds',adapterSec,'relativeBoundRatio',ratio); %#ok<AGROW>
                if ~ok, error('NF:compute:Accuracy','GEMM failed its finite, precision-scaled error bound.'); end
            end
        catch problem
            % Prevent a failing precision from using earlier passing sizes.
            hit=strcmp(g.id,{rows.id}) & strcmp(precision,{rows.precision});
            if any(hit), [rows(hit).correct]=deal(false); end
            notes{end+1}=sprintf('%s %s calibration: %s',g.id,precision,problem.message); %#ok<AGROW>
        end
    end
end
end

function cap=capacity(g,hostFree,dims,width,fraction)
% Account for calibration operands, two outputs, double reference/scale
% products, and the vendor's device buffers. Leave the policy reserve intact.
counts=[dims(1)*dims(3),dims(2)*dims(3),dims(1)*dims(2)];
device=width*sum(counts);
fixtureHost=(32+2*width)*sum(counts);
host=fixtureHost;
if nf_compute_host_staging(g), host=host+device; end
cap=nf_resource_gpu_capacity(g,hostFree,device,host,max(counts)*width,fraction);
% Vendor libraries can request temporary buffers beyond the operands. For
% CPU-visible device buffers reserve space for the host reference fixture
% before passing the adapter a ceiling for its own scratch and operands.
if strcmp(cap.status,'fits') && nf_compute_host_staging(g)
    cap.budgetBytes=min(cap.deviceBudgetBytes,cap.hostBudgetBytes-fixtureHost);
end
end

function [cpuSec,deviceSec,adapterSec,ratio]=measure(gateway,id,s,precision,budget,progress)
% Signed, non-dyadic, asymmetric entries exercise cancellation and layout.
% The accepted elementwise CPU/device difference scales with the absolute
% dot product and K*epsilon. Also bound the relative norm of the residual
% against the observed CPU output. This second fixture check rejects an
% all-zero or sign-flipped result even if an extremely long, cancelling dot
% product makes the conventional absolute bound uninformative.
m=s(1); n=s(2); k=s(3);
a=reshape(cast(sin((1:m*k)*.1273),precision),m,k);
b=reshape(cast(cos((1:k*n)*.3217),precision),k,n);
scale=abs(double(a))*abs(double(b));
bound=max(realmin('double'),4*k*double(eps(precision))*scale);
relativeLimit=min(1e-3,32*sqrt(k)*double(eps(precision)));
host=zeros(1,3); device=host; adapter=host; ratio=0;
for pass=0:3
    progress();
    t=tic; expected=a*b; hostElapsed=toc(t);
    t=tic;
    if ~all(isfinite(a(:))) || ~all(isfinite(b(:))), error('NF:compute:Fixture','Nonfinite fixture.'); end
    kernel=tic; observed=gateway('gemm',id,a,b,budget); kernelElapsed=toc(kernel);
    okay=isa(observed,precision) && isreal(observed) && isequal(size(observed),[m n]) && all(isfinite(observed(:)));
    elapsed=toc(t);
    if ~okay, error('NF:compute:Fixture','Vendor result has invalid shape, class or entries.'); end
    reference=double(expected(:)); diff=double(observed(:))-reference;
    componentwise=max(abs(diff)./bound(:));
    normwise=norm(diff)/(max(realmin('double'),norm(reference))*relativeLimit);
    ratio=max([ratio,componentwise,normwise]);
    if pass, host(pass)=hostElapsed; device(pass)=elapsed; adapter(pass)=kernelElapsed; end
end
cpuSec=median(host); deviceSec=median(device); adapterSec=median(adapter);
end
