function [out,route]=nf_compute(op,varargin)
% NF_COMPUTE  Apply an NF matrix operation using the active machine policy.
%   B = nf_compute('permute',A,order)
%   B = nf_compute('ipermute',A,order)
%   C = nf_compute('mtimes',A,B)
%   [B,route] = nf_compute(...) returns id, backend, and reason for this call.
%   route = nf_compute('plan','permute',A,order) checks this production job
%   against the current profile and live budgets without running a kernel.
%
% Ordinary inputs, errors, dimensions and CPU arithmetic follow the original
% interpreter operation. Dense real/complex single or double permutations use a
% qualified byte-moving kernel. Dense real single/double matrix products use
% the CPU reference unless allowNonBitwiseGemm explicitly permits a different
% summation order. This setting is independent of robust vs standard arithmetic.
% Unsupported signatures and unsuccessful device execution use the original
% inputs on CPU. NF consumes no simulation RNG values to plan or execute jobs.
%
% NF_INIT or NF_RESOURCES establishes the active profile. Low-level calls
% before initialization run on CPU. NF_COMPUTE('enabled') reads the master
% policy without any probing. A local guard = NF_COMPUTE('cpuScope') forces
% nested calls to CPU until the guard is released (including after an error).
route=struct('id','cpu','backend','cpu','reason','CPU reference.');
plan=strcmp(op,'plan');
if plan
    if isempty(varargin), error('NeuroFreq:ComputeOperation','Supply an operation and its two operands.'); end
    op=varargin{1}; varargin(1)=[];
end
if ~plan && strcmp(op,'enabled')
    cfg=nf_resources('active');
    out=scope_depth(0)==0 && ~isempty(cfg) && cfg.policy.useAccelerators;
    return
elseif ~plan && strcmp(op,'cpuScope')
    scope_depth(1);
    out=onCleanup(@() scope_depth(-1));
    return
end
if numel(varargin)~=2 || ~any(strcmp(op,{'mtimes','permute','ipermute'}))
    error('NeuroFreq:ComputeOperation','Use permute, ipermute or mtimes with its two operands.');
end
a=varargin{1}; b=varargin{2};
cfg=nf_resources('active');
enabled=scope_depth(0)==0 && ~isempty(cfg) && cfg.policy.useAccelerators;
if ~enabled
    % Explicitly resident legacy GPU arrays must honor the CPU reference
    % switch. Gathering transfers their existing bytes back to host memory.
    if ~plan && isa(a,'gpuArray'), a=gather(a); end
    if ~plan && isa(b,'gpuArray'), b=gather(b); end
    route.reason='CPU reference selected or no initialized profile.';
elseif isa(a,'gpuArray') || isa(b,'gpuArray')
    % Keep MATLAB's explicitly resident arrays on their originating backend.
    % External-worker qualification governs host inputs only.
    route=struct('id','gpuArray','backend','matlab-gpuArray','reason','Explicitly resident input.');
elseif isfield(cfg.calibration,'dispatch') && ~isempty(cfg.calibration.dispatch)
    % Most pipeline calls are ineligible (small, sparse, mixed class, or a
    % workload with no timing). Reject these before probing the OS/driver.
    job=nf_compute_job(op,a,b);
    if ~isempty(job) && (~strcmp(job.operation,'gemm') || cfg.policy.allowNonBitwiseGemm)
        try
            [device,worker,why]=nf_compute_choose(cfg,job);
            route.reason=why;
            if ~isempty(device)
                if strcmp(job.operation,'gemm') && (~all(isfinite(a(:))) || ~all(isfinite(b(:))))
                    route.reason='Nonfinite matrix products use the CPU reference.';
                elseif plan
                    route=struct('id',device.id,'backend',device.backend,'reason',why);
                else
                    result=nf_compute_execute(worker,device.id,job,a,b);
                    if ~strcmp(job.operation,'gemm') || all(isfinite(result(:)))
                        out=result;
                        route=struct('id',device.id,'backend',device.backend,'reason',why);
                        return
                    end
                    route.reason='Device product overflowed; using the CPU reference.';
                end
            end
        catch problem
            % Worker startup/IO/allocations can fail after the live check.
            % Never consume a partial output. Run the original expression.
            route.reason=['CPU retry after accelerator failure: ' problem.message];
        end
    end
end
if plan, out=route; return; end
switch op
    case 'mtimes', out=a*b;
    case 'permute', out=permute(a,b);
    case 'ipermute', out=ipermute(a,b);
end

end

function depth=scope_depth(change)
% Count live CPU guards without capturing the calling function's workspace.
% Independent guards support nested calls and restore policy during unwinding.
persistent scopes
if isempty(scopes), scopes=0; end
scopes=max(0,scopes+change);
depth=scopes;
end
