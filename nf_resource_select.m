function choice = nf_resource_select(config,job,varargin)
% NF_RESOURCE_SELECT  Recommend a provider for a host-to-host benchmark workload.
% choice = nf_resource_select(config,job) probes resources again before selection.
% For production permutations and real dense products, use
% nf_compute('plan',operation,A,B) to inspect the actual transport-based policy.
% For an offline plan or test, supply an explicit third argument liveInventory.
% Candidate availableBytes holds reported free memory. For Metal, the
% recommended working-set allowance has its own recommendedAvailableBytes
% field. Compare deviceWorkingBytes and hostWorkingBytes with their respective
% deviceBudgetBytes and hostBudgetBytes when the staging footprints differ.
% workingBytes is the peak across simultaneous inputs, outputs, staging and
% scratch (combined host + device on shared-memory machines). The host-to-host
% fixtures need distinct host and OpenCL buffers. Add backend-specific scratch.
% job requires operation, precision, n and workingBytes. Optional
% largestAllocationBytes, accumulatorPrecision, arithmetic, requireBitwise (default true),
% complex (default false) and residency (default 'host-to-host').
% Arithmetic inherits the surrounding NF scope, with standalone default robust.
% An explicit job.arithmetic takes precedence. For copy, n is the number of elements. For gemm it is the side of each
% real square matrix. Neither fixture certifies the outputs of an NF routine.
% For operation 'fft' the CPU fixture is fft(A,[],1) with a complex N-by-8
% matrix. Specify job.shape=[n,8], job.complex=true, and job.dimension=1
% (the FFT axis defaults to 1). Only exact tested lengths have estimates.
%
% Read the selected provider and evidence together. A matching device name alone does
% not establish usable VRAM, implementation support, correctness or a measured speed
% advantage for the request.
if nargin<2 || nargin>3 || ~isstruct(config) || ~isscalar(config) || ...
        ~all(isfield(config,{'inventory','calibration','policy'})) || ...
        ~isstruct(job) || ~isscalar(job) || ~all(isfield(job,{'operation','precision','n','workingBytes'}))
    error('NF:resource:Job','Supply a resource configuration and a job with operation, precision, n and workingBytes.');
end
op = lower(label(job.operation)); precision = lower(label(job.precision));
accum = lower(label(nf_resource_value(job,'accumulatorPrecision',precision)));
residency = lower(label(nf_resource_value(job,'residency','host-to-host')));
isComplex = nf_resource_value(job,'complex',false);
if ~isscalar(isComplex) || ~(islogical(isComplex) || (isnumeric(isComplex) && isreal(isComplex) && any(isComplex==[0 1])))
    error('NF:resource:Complex','complex must be a scalar logical.');
end
if isfield(job,'arithmetic')
    mode = lower(label(job.arithmetic));
elseif exist('hnf_arithmetic_enabled','file')==2 && ~hnf_arithmetic_enabled()
    mode = 'standard';
else
    mode = 'robust';
end
if ~any(strcmp(mode,{'robust','standard'})), error('NF:resource:Mode','Expected robust or standard arithmetic.'); end
n = job.n;
if ~positive(n) || n~=fix(n) || n>flintmax
    error('NF:resource:Size','n must be a positive exactly representable integer.');
end
fftJob = strcmp(op,'fft');
shape = nf_resource_value(job,'shape',[]); dim = nf_resource_value(job,'dimension',1);
if fftJob && ~isempty(shape) && (~isnumeric(shape) || ~isreal(shape) || ~isvector(shape) || ...
        any(~isfinite(shape) | shape<1 | shape~=fix(shape) | shape>flintmax))
    error('NF:resource:Shape','FFT shape must contain positive exact dimensions.');
end
if fftJob && (~positive(dim) || dim~=fix(dim)), error('NF:resource:Dimension','FFT dimension must be a positive integer.'); end
if fftJob
    matches = logical(isComplex) && isequal(double(shape(:).'),[double(n) 8]) && dim==1;
else
    matches = ~isComplex;
end
signatureMatches = matches && strcmp(residency,'host-to-host');
if ~positive(job.workingBytes), error('NF:resource:Size','workingBytes must be a positive finite byte count.'); end
peak = double(job.workingBytes);
largest = nf_resource_value(job,'largestAllocationBytes',peak);
if ~positive(largest) || largest>peak
    error('NF:resource:Size','largestAllocationBytes must be positive and at most workingBytes.');
end
exact = nf_resource_value(job,'requireBitwise',true);
if ~isscalar(exact) || ~(islogical(exact) || (isnumeric(exact) && isreal(exact) && any(exact==[0 1])))
    error('NF:resource:Bitwise','requireBitwise must be a scalar logical.');
end
policy = config.policy; fraction = nf_resource_value(policy,'memoryFraction',0.8);
if ~positive(fraction) || fraction>1, error('NF:resource:Headroom','memoryFraction must be in (0,1].'); end
disabled = nf_resource_value(policy,'disabledDevices',{});
if ~iscellstr(disabled), error('NF:resource:DisabledDevices','disabledDevices must be a cell array of IDs.'); end
inventory = config.inventory; cal = config.calibration;
notes = {};
if nargin==3
    live = varargin{1};
    source = 'supplied snapshot';
    if isfield(live,'workerPath')
        workerKey=nf_resource_worker_key(live.workerPath);
    else
        workerKey=nf_resource_value(live,'workerKey','');
    end
else
    source = 'live probe'; workerKey = '';
    [live.cpu,live.memory,live.host] = nf_resource_host();
    live.gpus = struct([]);
    if nf_resource_value(policy,'useAccelerators',true)
        try
            [live.gpus,~,notes,~,workerPath] = nf_resource_gpus('probe',policy);
            if ~isempty(live.gpus), workerKey=nf_resource_worker_key(workerPath); end
        catch err
            notes = {['GPU probe: ' err.message]};
        end
    end
end
if ~isstruct(live) || ~isscalar(live) || ~all(isfield(live,{'cpu','memory','host','gpus'}))
    error('NF:resource:Inventory','Live inventory requires cpu, memory, host and gpus.');
end
candidate = struct('id','','backend','','fits',false,'eligible',false,'availableBytes',NaN, ...
    'workingBytes',NaN,'deviceWorkingBytes',NaN,'hostWorkingBytes',NaN,'budgetBytes',NaN,'deviceBudgetBytes',NaN,'hostBudgetBytes',NaN, ...
    'recommendedAvailableBytes',NaN,'maxAllocationBytes',NaN,'capacityStatus','unknown','capacityReason','', ...
    'estimatedSeconds',NaN,'evidence','','measurementSizes',[],'reason','');
choice = struct('id','','status','indeterminate','estimatedSeconds',NaN,'reason','', ...
    'operation',op,'precision',precision,'accumulatorPrecision',accum,'arithmetic',mode, ...
    'complex',logical(isComplex),'residency',residency, ...
    'requireBitwise',logical(exact),'resourceSource',source,'candidates',repmat(candidate,0,1), ...
    'notes',{notes},'qualification','Fixture timings are not a scientific bit-equivalence certificate.');
knownPrecision = any(strcmp(precision,{'single','double'}));
gpuBenchmark = any(strcmp(op,{'copy','gemm'}));
benchmark = gpuBenchmark || fftJob;
operationBytes = 0;
if benchmark && knownPrecision
    elementBytes = (4 + 4*strcmp(precision,'double'))*(1+double(isComplex));
    if fftJob
        if isempty(shape), inputCount=n; else, inputCount=prod(double(shape)); end
        inputBytes = inputCount*elementBytes;
        % Padding to the requested length can give a larger output than input.
        columnCount=1;
        if ~isempty(shape)
            axisLength=1; if dim<=numel(shape), axisLength=double(shape(dim)); end
            columnCount=inputCount/axisLength;
        end
        outputBytes = columnCount*n*2*(4+4*strcmp(precision,'double'));
        operationBytes = inputBytes+outputBytes; arrayBytes=max(inputBytes,outputBytes);
    elseif strcmp(op,'copy')
        arrayBytes=n*elementBytes; operationBytes=2*arrayBytes;
    else
        arrayBytes=n*n*elementBytes; operationBytes=3*arrayBytes;
    end
    peak = max(peak,operationBytes); largest = max(largest,arrayBytes);
end
choice.workingBytes = peak; choice.largestAllocationBytes = largest;
cpu = candidate; cpu.workingBytes = peak; cpu.id = 'cpu'; cpu.backend = 'cpu';
cpu.availableBytes = nf_resource_value(live.memory,'availableBytes',NaN);
[cpu.fits,cpu.capacityReason,cpu.capacityStatus,cpu.budgetBytes] = fits(cpu.availableBytes,peak,fraction);
cpu.hostBudgetBytes=cpu.budgetBytes; cpu.hostWorkingBytes=peak;
cpu.reason = cpu.capacityReason;
if any(strcmp('cpu',disabled))
    cpu.reason = 'Disabled by policy.';
elseif cpu.fits
    if ~knownPrecision || ~any(strcmp(accum,{'single','double'}))
        cpu.reason = 'No CPU implementation qualified here for the requested storage/accumulator types.';
    else
        cpu.eligible = true;
        cpu.reason = 'CPU reference remains available subject to its routine-specific contract.';
    end
end
environmentMatches = nf_compute_environment_matches(inventory,live,cal);
fftMatches = ~fftJob || (isfield(cal,'fftContext') && isequaln(cal.fftContext,nf_resource_fft_context()));
if cpu.eligible && benchmark && environmentMatches && fftMatches && strcmp(accum,precision) && signatureMatches
    [cpu.estimatedSeconds,cpu.evidence,cpu.measurementSizes] = estimate(cal,cpu.id,op,precision,n,false);
elseif cpu.eligible && ~environmentMatches
    cpu.evidence = 'Host/runtime calibration does not match the supplied configuration.';
end
choice.candidates = cpu;
for k = 1:numel(live.gpus)
    gpu = live.gpus(k); c = candidate; c.id = gpu.id; c.backend = nf_resource_value(gpu,'backend','');
    c.workingBytes = peak;
    shared = ~strcmpi(nf_resource_value(gpu,'memoryDomain','unknown'),'device');
    if shared && strcmp(residency,'host-to-host'), c.workingBytes=max(peak,2*operationBytes); end
    % workingBytes includes host and device staging in a shared pool. For
    % the fixture's device budget, peak covers at least its device buffers.
    cap=nf_resource_gpu_capacity(gpu,cpu.availableBytes,peak,c.workingBytes,largest,fraction);
    c.availableBytes=cap.freeBytes; c.recommendedAvailableBytes=cap.recommendedAvailableBytes;
    c.maxAllocationBytes=cap.maxAllocationBytes; c.budgetBytes=cap.budgetBytes;
    c.hostBudgetBytes=cap.hostBudgetBytes; c.deviceBudgetBytes=cap.deviceBudgetBytes;
    c.deviceWorkingBytes=peak; c.hostWorkingBytes=c.workingBytes;
    c.fits=strcmp(cap.status,'fits'); c.capacityStatus=cap.status; c.capacityReason=cap.reason;
    if strcmp(cap.status,'too-large'), c.capacityStatus='insufficient'; end
    c.reason = c.capacityReason;
    if isfield(policy,'useAccelerators') && ~policy.useAccelerators
        c.reason = 'Accelerator use is disabled in the local machine configuration.';
    elseif any(strcmp(disabled,c.id))
        c.reason = 'Disabled by policy.';
    elseif ~nf_resource_value(gpu,'usable',false)
        c.reason = 'The device has no usable execution provider.';
    elseif ~c.fits
        % The live memory check supplied the reason.
    elseif ~gpuBenchmark || ~knownPrecision || ~strcmp(accum,precision) || ~signatureMatches
        c.reason = 'No matching calibration for this operation, precision, complexity and residency.';
    elseif exact && ~strcmp(op,'copy')
        c.reason = 'The benchmark supplies no general bitwise qualification for this GPU implementation.';
    elseif strcmp(op,'gemm') && strcmp(precision,'double') && ~nf_resource_value(gpu,'fp64',false)
        c.reason = 'Double precision capability is unconfirmed.';
    elseif isempty(workerKey) || ~strcmp(nf_resource_value(cal,'workerKey',''),workerKey) || ~strcmp(nf_resource_value(cal,'worker',''),nf_resource_value(policy,'worker',''))
        c.reason = 'GPU worker or kernel source identity is unavailable or changed since calibration.';
    elseif ~environmentMatches || ~nf_compute_same_gpu(inventory,gpu)
        c.reason = 'Device or host calibration is absent or stale.';
    else
        [c.estimatedSeconds,c.evidence,c.measurementSizes] = estimate(cal,c.id,op,precision,n,logical(exact));
        c.eligible = positive(c.estimatedSeconds);
        if c.eligible, c.reason = 'Comparable host-to-host fixture timing available.';
        else, c.reason = 'No validated timing for the requested size and signature.'; end
    end
    choice.candidates(end+1,1) = c;
end
rows = choice.candidates;
times = [rows.estimatedSeconds]; eligible = [rows.eligible] & isfinite(times) & times>0;
if any(eligible)
    indices = find(eligible); [~,i] = min(times(indices)); winner = rows(indices(i));
    choice.id = winner.id; choice.estimatedSeconds = winner.estimatedSeconds;
    choice.status = 'estimated'; choice.reason = [winner.evidence ' Lowest estimate among measured, eligible candidates.'];
elseif cpu.eligible
    choice.id = 'cpu'; choice.status = 'cpu-reference';
    if ~benchmark
        choice.reason = 'Operation has no benchmark here. Use its CPU reference with the requested arithmetic and precision.';
    elseif ~signatureMatches
        choice.reason = 'No timing matches the requested complexity and residency; the CPU route requires a host-accessible copy.';
    elseif ~strcmp(accum,precision)
        choice.reason = 'Mixed precision requires the CPU implementation to honor the specified accumulator. No matching timing was measured.';
    else
        choice.reason = 'Use the CPU reference for this mode. No qualified timing predicts this job.';
    end
else
    choice.reason = 'No live candidate satisfies the memory, policy and precision requirements with sufficient evidence.';
end
end

function [seconds,evidence,sizes] = estimate(cal,id,op,precision,n,byteCopyRequired)
% Build a time estimate from passing measurements for the exact provider, operation
% and precision. Interpolate only within the measured size range and return the
% supporting sizes with the estimate.
seconds = NaN; sizes = []; evidence = '';
rows = nf_resource_value(cal,'measurements',struct([]));
required = {'id','precision','operation','n','seconds','correct','scope','repetitions'};
if isempty(rows) || ~all(isfield(rows,required)), return; end
keep = strcmp({rows.id},id) & strcmp({rows.operation},op) & strcmp({rows.precision},precision) & ...
    strcmp({rows.scope},'host-to-host') & [rows.repetitions]==5;
rows = rows(keep);
if isempty(rows) || any(~[rows.correct]), return; end
if byteCopyRequired && (~isfield(rows,'byteCopy') || ~all([rows.byteCopy])), return; end
switch op
    case 'copy', allowed = [4096 65536 1048576];
    case 'gemm', allowed = [32 96 256];
    case 'fft'
        allowed = [256 1000 4096];
        if ~all(isfield(rows,{'shape','complex','dimension'})) || ...
                ~all(arrayfun(@(r) isequal(r.shape,[r.n 8]) && isequal(r.complex,true) && isequal(r.dimension,1),rows))
            return
        end
    otherwise, return
end
x = [rows.n]; y = [rows.seconds];
if any(~ismember(x,allowed)) || any(~isfinite(y) | y<=0) || numel(unique(x))~=numel(x), return; end
hit = find(x==n,1);
if ~isempty(hit)
    seconds = y(hit); sizes = x(hit); evidence = 'Measured warm median at the requested size.'; return
end
if strcmp(op,'fft'), return; end   % Plan cost depends on factorization.
[x,order] = sort(x); y = y(order);
lower = find(x<n,1,'last'); upper = find(x>n,1,'first');
if isempty(lower) || isempty(upper), return; end
power = 1 + 2*strcmp(op,'gemm');
t = (n^power-x(lower)^power)/(x(upper)^power-x(lower)^power);
seconds = (1-t)*y(lower) + t*y(upper); sizes = x([lower upper]);
evidence = 'Interpolated between two measured warm medians; transfer and compute mix can change with size.';
end

function [ok,reason,status,budget] = fits(free,peak,fraction)
% Apply the policy fraction to live free bytes and compare with peak bytes. Preserve
% an unknown status when the budget cannot be established.
budget=NaN; status='unknown'; ok=false;
if ~isnumeric(free) || ~isscalar(free) || ~isreal(free) || ~isfinite(free) || free<0
    reason='Live available memory is unknown.'; return
end
budget = fraction*double(free); ok = peak<=budget;
if ok, status='fits'; reason='Peak fits the usable live memory budget.';
else, status='insufficient'; reason='Estimated peak exceeds the usable live memory budget.'; end
end

function yes = positive(x)
% Accept a single finite real value above zero for measured time or job size.
yes = isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x) && x>0;
end


function s = label(x)
% Normalize a nonempty scalar text job label to a character row or raise a
% job-description error before comparing operation names.
if isa(x,'string') && isscalar(x), x=char(x); end
if ~ischar(x) || ~isrow(x) || isempty(x), error('NF:resource:Job','Expected a nonempty text scalar.'); end
s=x;
end
