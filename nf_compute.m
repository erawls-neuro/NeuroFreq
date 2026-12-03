function [out,route]=nf_compute(op,varargin)
% NF_COMPUTE  Apply an NF matrix operation using the active machine policy.
%   B = nf_compute('permute',A,order)
%   B = nf_compute('ipermute',A,order)
%   C = nf_compute('mtimes',A,B)
%   [B,route] = nf_compute(...) returns id, backend, and reason for this call.
%   route = nf_compute('plan','mtimes',A,B) checks this production job
%   against the current profile and live budgets without running a kernel.
%
% PERMUTE and IPERMUTE use the interpreter's exact array layout operations.
% Host-to-host, dense, real, matching single or double products may use a
% calibrated vendor BLAS MEX if allowNonBitwiseGemm permits different rounding.
% This decision is independent of robust/standard arithmetic. GPU-resident
% MATLAB inputs are gathered for the same NF policy and host-output contract.
% Device failures retry the original operands on CPU. No random draws are used.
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
% NF owns host results. Explicit MATLAB GPU storage can only enter the
% host-based adapter after gathering; planning a resident input is conservative.
resident=isa(a,'gpuArray') || isa(b,'gpuArray');
if ~plan
    if isa(a,'gpuArray'), a=gather(a); end
    if isa(b,'gpuArray'), b=gather(b); end
end
if ~enabled
    route.reason='CPU reference selected or no initialized profile.';
elseif ~strcmp(op,'mtimes')
    route.reason='The interpreter supplies the exact array permutation.';
elseif ~cfg.policy.allowNonBitwiseGemm
    route.reason='CPU-reference GEMM rounding selected in the machine policy.';
elseif resident
    route.reason='Explicitly resident inputs use the gathered CPU reference.';
else
    job=nf_compute_job(op,a,b);
    if ~isempty(job)
        try
            [device,gateway,budget,route.reason]=nf_compute_choose(cfg,job);
            if ~isempty(device)
                if ~all(isfinite(a(:))) || ~all(isfinite(b(:)))
                    route.reason='Nonfinite inputs use the CPU reference.';
                elseif plan
                    route.id=device.id; route.backend=device.backend;
                else
                    result=gateway('gemm',device.id,a,b,budget);
                    if isa(result,class(a)) && isreal(result) && isequal(size(result),job.dims(1:2)) && all(isfinite(result(:)))
                        out=result; route.id=device.id; route.backend=device.backend; return
                    end
                    route.reason='Vendor result was nonfinite or malformed; using the CPU reference.';
                end
            end
        catch problem
            route.reason=['CPU retry after vendor GEMM failure: ' problem.message];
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
