function [row,note]=nf_compute_measure_case(g,gateway,policy,progress,probeSeconds,hostFree,op,args)
% NF_COMPUTE_MEASURE_CASE  Qualify and time one exact synchronous workload.
% Each timed adapter call includes packing, transfers, workspace, numerical
% acceptance and output reconstruction. The reference uses the exact same
% native signature. False rows cannot authorize subsequent dispatch.
row=[]; note=''; job=nf_compute_job(op,args{:});
if isempty(job) || ~all(ismember(job.requiredOps,g.executionOps)), return; end
hostPeak=job.outputBytes;
if nf_compute_host_staging(g), hostPeak=hostPeak+job.deviceBytes; end
cap=nf_resource_gpu_capacity(g,hostFree,job.deviceBytes,hostPeak,job.largestBytes,policy.memoryFraction);
if ~strcmp(cap.status,'fits'), return; end
budget=cap.deviceBudgetBytes;
if nf_compute_host_staging(g), budget=min(budget,cap.hostBudgetBytes-job.outputBytes); end
row=struct('id',g.id,'backend',g.backend,'operation',job.operation,'precision',job.precision, ...
    'family',job.family,'dims',job.dims,'work',prod(double(job.outputShape)), ...
    'correct',false,'seconds',NaN,'cpuSeconds',NaN,'mexSeconds',NaN,'relativeBoundRatio',Inf);
try
    times=zeros(1,3); host=times; ratio=0;
    for j=0:3
        progress(); t=tic; expected=nf_compute_reference(op,args,false); ct=toc(t);
        t=tic; observed=nf_compute_execute(gateway,g.id,job,args,budget); vt=toc(t);
        if ~isequal(size(expected),size(observed)) || ~isa(observed,class(expected)) || isreal(expected)~=isreal(observed)
            error('NF:compute:Fixture','Result shape, realness or class differed from host.');
        end
        if strcmp(job.operation,'permute')
            err=double(~isequal(typecast(expected(:),'uint8'),typecast(observed(:),'uint8')))*2;
        else
            % A complex residual tests sign, phase, axis ordering and inverse
            % normalization. Noninteger fixtures expose reduced input precision.
            scale=max(realmin('double'),norm(double(expected(:))));
            limit=16*max(1,log2(double(max(job.dims))))*double(eps(job.precision));
            err=norm(double(observed(:))-double(expected(:)))/(scale*limit);
        end
        ratio=max(ratio,err); if ~isfinite(err) || err>1, error('NF:compute:Fixture','Error ratio %.5g exceeds one.',err); end
        if j>0, times(j)=vt; host(j)=ct; end
    end
    row.correct=true; row.mexSeconds=median(times); row.seconds=median(times)+probeSeconds;
    row.cpuSeconds=median(host); row.relativeBoundRatio=ratio;
catch failure
    note=sprintf('%s %s %s %s: %s',g.id,op,job.precision,mat2str(job.dims),failure.message);
end
end
