function [out,route,p]=nf_compute(op,varargin)
% NF_COMPUTE  Execute an NF host operation with the active machine policy.
%   [out,route] = nf_compute('fft',X,[],dim)       % also ifft, fft2, ifft2
%   Z = nf_compute('hilbert',X)                    % optional signal provider
%   [out,route] = nf_compute('conv',a,b,'same')   % full, same or valid
%   [R,route,p] = nf_compute('chol',A,'upper')    % p requests native flag
%   X = nf_compute('trsm',A,B,'lower')            % nonunit triangular solve
%   s = nf_compute('svdvals',A)                   % singular values in descending order
%   C = nf_compute('mtimes',A,B)
%   B = nf_compute('permute',A,order)               % also ipermute
%   route = nf_compute('plan','fft',X,[],2)
%   job = nf_compute('describe','fft',X,[],2)    % input for nf_resource_select
%   enabled = nf_compute('enabled','fft')          % low-cost policy lookup
%   guard = nf_compute('cpuScope')                  % force nested CPU execution
%
% Each eligible operation requires matching accuracy, timing, live memory
% and allocation evidence. Arithmetic mode remains independent of resource
% choice. Defaults use CPU rounding. A recoverable failure retries the
% original inputs, including native error and partial-factor behavior.
route=struct('id','cpu','backend','cpu','reason','CPU reference.'); p=[];
plan=strcmp(op,'plan');
if plan
    if isempty(varargin), error('NeuroFreq:ComputeOperation','Supply an operation to plan.'); end
    op=varargin{1}; varargin(1)=[];
end
if ~plan && strcmp(op,'describe')
    out=nf_compute_job(varargin{:});
    if ~isempty(out)
        out.n=out.dims(1); out.workingBytes=out.deviceBytes; out.largestAllocationBytes=out.largestBytes;
        out.requireBitwise=true; out.complex=~isreal(varargin{2});
        if strcmp(out.operation,'gemm'), out.shape=out.dims; end
    end
    return
end
cfg=nf_resources('active');
enabled=scope_depth(0)==0 && ~isempty(cfg) && cfg.policy.useAccelerators;
if ~plan && strcmp(op,'enabled')
    out=enabled;
    if out && ~isempty(varargin)
        q=varargin{1}; if strcmp(q,'mtimes'), q='gemm'; end
        if strcmp(q,'ipermute'), q='permute'; end
        rows=nf_resource_value(cfg.calibration,'dispatch',[]);
        kinds={q}; if strcmp(q,'gemm'), kinds={'gemm','cgemm'}; end
        out=nf_compute_permitted(cfg.policy,q) && ~isempty(rows) && any(ismember({rows.operation},kinds) & [rows.correct]);
    end
    return
elseif ~plan && strcmp(op,'cpuScope')
    scope_depth(1); out=onCleanup(@() scope_depth(-1)); return
end
if ~any(strcmp(op,{'mtimes','permute','ipermute','fft','ifft','fft2','ifft2','conv','chol','trsm','svdvals','hilbert'}))
    error('NeuroFreq:ComputeOperation','Unknown compute operation.');
end
resident=cellfun(@(x) isa(x,'gpuArray'),varargin);
if ~plan && any(resident)
    varargin(resident)=cellfun(@gather,varargin(resident),'UniformOutput',false);
end
if ~enabled
    route.reason='CPU reference selected or no initialized profile.';
elseif any(resident)
    route.reason='Explicitly resident inputs use the gathered CPU reference.';
elseif ~nf_compute_permitted(cfg.policy,op)
    route.reason='CPU-reference rounding selected in the machine policy.';
else
    try
        % Describe the inputs without allocating any matrix-sized staging.
        % All optional-provider failures retain the original built-in semantics.
        job=nf_compute_job(op,varargin{:});
        if isempty(job)
            route.reason='This input signature uses the interpreter reference.';
        else
            [device,gateway,budget,route.reason]=nf_compute_choose(cfg,job);
            if ~isempty(device)
                if plan
                    if strcmp(job.operation,'permute') && ~nf_compute_permute_values(varargin{1})
                        route.reason='Values outside the exact-copy domain use CPU permutation.';
                    elseif any(cellfun(@(x) isnumeric(x) && any(~isfinite(x(:))),varargin))
                        route.reason='Nonfinite inputs use the CPU reference.';
                    else
                        route.id=device.id; route.backend=device.backend;
                    end
                else
                    out=nf_compute_execute(gateway,device.id,job,varargin,budget);
                    route.id=device.id; route.backend=device.backend;
                    if strcmp(op,'chol'), p=0; end
                    return
                end
            end
        end
    catch problem
        route.reason=['CPU retry after vendor operation failure: ' problem.message];
    end
end
if plan, out=route; return; end
[out,p]=nf_compute_reference(op,varargin,nargout>=3);
end

function depth=scope_depth(change)
% Count live CPU guards without capturing the calling function's workspace.
% Independent guards support nested calls and restore policy during unwinding.
persistent scopes
if isempty(scopes), scopes=0; end
scopes=max(0,scopes+change);
depth=scopes;
end
