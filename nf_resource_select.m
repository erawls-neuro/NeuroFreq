function choice = nf_resource_select(config,job,varargin)
% NF_RESOURCE_SELECT  Recommend a provider for a host-to-host benchmark workload.
% choice = nf_resource_select(config,job) probes resources again before selection.
% For FFT, convolution, solver or permutation workloads, obtain an exact job
% with job=nf_compute('describe',operation,operands{:}). An empty job means
% that signature runs on the host. To allow rounded vendor results, set
% job.requireBitwise=false independently of the machine's opt-in.
% For ordinary analysis calls, use
% nf_compute('plan',operation,A,B) to inspect the same in-process MEX routing policy.
% For an offline plan or test, supply an explicit third argument liveInventory.
% Candidate availableBytes holds reported free memory. For Metal, the
% recommended working-set allowance has its own recommendedAvailableBytes
% field. Compare deviceWorkingBytes and hostWorkingBytes with their respective
% deviceBudgetBytes and hostBudgetBytes when the staging footprints differ.
% workingBytes is the peak across simultaneous inputs, outputs, staging and
% scratch (combined host + device on shared-memory machines). The host-to-host
% fixtures need distinct host and device buffers. Add backend-specific scratch.
% job requires operation, precision, workingBytes, and n or GEMM shape=[M N K]. Optional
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
        ~isstruct(job) || ~isscalar(job) || ~all(isfield(job,{'operation','precision','workingBytes'}))
    error('NF:resource:Job','Supply a resource configuration and a job with operation, precision and workingBytes.');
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
shape=nf_resource_value(job,'shape',[]);
isGemm=strcmp(op,'gemm');
extended=~isGemm && any(strcmp(op,{'fft','ifft','fft2','ifft2','chol','trsm','svdvals','cgemm','conv','hilbert','permute'})) && ...
    all(isfield(job,{'family','dims','requiredOps','outputBytes','deviceBytes','largestBytes'}));
family=''; required={'gemm'};
n=nf_resource_value(job,'n',[]);
if isGemm && ~isempty(shape)
    if ~isnumeric(shape) || ~isreal(shape) || ~isvector(shape) || numel(shape)~=3 || ...
            any(~isfinite(shape) | shape<1 | shape~=fix(shape)) || prod(double(shape))>flintmax
        error('NF:resource:Shape','GEMM shape must be three positive exact dimensions [M N K].');
    end
    dims=double(shape(:).');
    if isempty(n), n=dims(1); end
else
    dims=[];
end
if ~positive(n) || n~=fix(n) || n>flintmax
    error('NF:resource:Size','n must be a positive exactly representable integer.');
end
fftJob = strcmp(op,'fft') && ~extended;
if extended
    family=job.family; dims=job.dims; required=job.requiredOps;
end
if isGemm && isempty(dims), dims=repmat(double(n),1,3); end
dim = nf_resource_value(job,'dimension',1);
if fftJob && ~isempty(shape) && (~isnumeric(shape) || ~isreal(shape) || ~isvector(shape) || ...
        any(~isfinite(shape) | shape<1 | shape~=fix(shape) | shape>flintmax))
    error('NF:resource:Shape','FFT shape must contain positive exact dimensions.');
end
if fftJob && (~positive(dim) || dim~=fix(dim)), error('NF:resource:Dimension','FFT dimension must be a positive integer.'); end
if fftJob
    matches = logical(isComplex) && isequal(double(shape(:).'),[double(n) 8]) && dim==1;
else
    matches = extended || ~isComplex;
end
signatureMatches = matches && strcmp(residency,'host-to-host');
% A legacy FFT job already describes enough geometry for an exact vendor
% lookup, including when its CPU N-by-8 benchmark does not match.
legacyFftGeometry=fftJob && ~isempty(shape) && dim<=numel(shape);
if legacyFftGeometry
    in=double(shape(dim)); stride=prod(double(shape(1:dim-1)));
    dims=[double(n) prod(double(shape))/in stride in]; required={'fft'};
    if isComplex, family='complex'; else, family='real'; end
end
vendorSignature=signatureMatches || (legacyFftGeometry && strcmp(residency,'host-to-host'));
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
    gatewayKey=nf_resource_value(live,'gatewayKey','');
else
    source = 'live probe'; gatewayKey = '';
    [live.cpu,live.memory,live.host] = nf_resource_host();
    live.gpus = struct([]); live.providers = struct([]);
    if nf_resource_value(policy,'useAccelerators',true)
        [live.gpus,~,notes,~,gatewayKey,~,live.providers] = nf_resource_gpus('probe',policy);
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
gpuBenchmark = isGemm || extended || legacyFftGeometry;
benchmark = gpuBenchmark || strcmp(op,'copy') || fftJob;
operationBytes = 0;
if extended
    operationBytes=job.deviceBytes; peak=max(peak,operationBytes); largest=max(largest,job.largestBytes);
elseif benchmark && knownPrecision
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
        footprint=elementBytes*[dims(1)*dims(3),dims(3)*dims(2),dims(1)*dims(2)];
        arrayBytes=max(footprint); operationBytes=sum(footprint);
    end
    peak = max(peak,operationBytes); largest = max(largest,arrayBytes);
end
if legacyFftGeometry && knownPrecision
    w=4+4*strcmp(precision,'double'); largestFFT=2*w*dims(1)*dims(2);
    peak=max(peak,2*largestFFT); largest=max(largest,largestFFT);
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
fftDerived=any(strcmp(op,{'fft','ifft','fft2','ifft2','hilbert','conv'}));
fftMatches = ~fftDerived || (isfield(cal,'fftContext') && isequaln(cal.fftContext,nf_resource_fft_context()));
if strcmp(op,'hilbert'), fftMatches=fftMatches && strcmp(nf_resource_value(cal,'hilbertSource',''),which('hilbert')); end
if cpu.eligible && benchmark && ~extended && environmentMatches && fftMatches && (~isGemm || all(dims==n)) && strcmp(accum,precision) && signatureMatches
    [cpu.estimatedSeconds,cpu.evidence,cpu.measurementSizes] = estimate(cal,cpu.id,op,precision,n);
elseif cpu.eligible && ~environmentMatches
    cpu.evidence = 'Host/runtime calibration does not match the supplied configuration.';
end
choice.candidates = cpu;
% Legacy worker timings and physical inventory alone cannot qualify an endpoint.
providers=nf_resource_value(live,'providers',struct([]));
preferred=nf_resource_value(policy,'preferredDevice','');
for k = 1:numel(providers)
    gpu = providers(k); c = candidate; c.id = gpu.id; c.backend = nf_resource_value(gpu,'backend','');
    c.workingBytes = peak;
    hostBacked = nf_compute_host_staging(gpu);
    hostPeak=peak;
    if legacyFftGeometry && knownPrecision
        hostPeak=9*largestFFT+2*w*prod(double(shape));
        if hostBacked, hostPeak=hostPeak+peak; end
        c.workingBytes=max(peak,hostPeak);
    elseif extended
        hostPeak=job.outputBytes+max(0,peak-operationBytes);
        if hostBacked, hostPeak=hostPeak+peak; end
        c.workingBytes=max(peak,hostPeak);
    elseif isGemm && knownPrecision && strcmp(residency,'host-to-host')
        % The existing mxArray inputs already occupy host RAM. Only the result
        % and explicitly declared extra workspace require new host memory.
        hostPeak=footprint(3)+max(0,peak-operationBytes);
        if hostBacked, hostPeak=hostPeak+peak; end
        c.workingBytes=max(peak,hostPeak);
    end
    cap=nf_resource_gpu_capacity(gpu,cpu.availableBytes,peak,hostPeak,largest,fraction);
    c.availableBytes=cap.freeBytes; c.recommendedAvailableBytes=cap.recommendedAvailableBytes;
    c.maxAllocationBytes=cap.maxAllocationBytes; c.budgetBytes=cap.budgetBytes;
    c.hostBudgetBytes=cap.hostBudgetBytes; c.deviceBudgetBytes=cap.deviceBudgetBytes;
    c.deviceWorkingBytes=peak; c.hostWorkingBytes=hostPeak;
    c.fits=strcmp(cap.status,'fits'); c.capacityStatus=cap.status; c.capacityReason=cap.reason;
    if strcmp(cap.status,'too-large'), c.capacityStatus='insufficient'; end
    c.reason = c.capacityReason;
    if isfield(policy,'useAccelerators') && ~policy.useAccelerators
        c.reason = 'Accelerator use is disabled in the local machine configuration.';
    elseif nf_compute_device_matches(gpu,disabled)
        c.reason = 'Disabled by policy.';
    elseif ~isempty(preferred) && ~nf_compute_device_matches(gpu,{preferred})
        c.reason = 'Another provider is preferred in the active policy.';
    elseif ~nf_resource_value(gpu,'usable',false) || ~all(ismember(required,nf_resource_value(gpu,'executionOps',{})))
        c.reason = 'The device has no usable execution provider.';
    elseif ~c.fits
        % The live memory check supplied the reason.
    elseif ~gpuBenchmark || ~knownPrecision || ~strcmp(accum,precision) || ~vendorSignature
        c.reason = 'No matching calibration for this operation, precision, complexity and residency.';
    elseif (exact && ~strcmp(op,'permute')) || ~nf_compute_permitted(policy,op)
        c.reason = 'The requested or configured precision policy requires the CPU reference.';
    elseif strcmp(precision,'double') && ~(nf_resource_value(gpu,'fp64Known',false) && nf_resource_value(gpu,'fp64',false))
        c.reason = 'Double precision capability is unconfirmed.';
    elseif nf_resource_value(cal,'schemaVersion',0)~=2 || isempty(gatewayKey) || ...
            ~strcmp(nf_resource_value(cal,'gatewayKey',''),gatewayKey)
        c.reason = 'The active vendor MEX and its calibration do not match.';
    elseif ~environmentMatches || ~fftMatches || ~nf_compute_same_gpu(inventory,gpu)
        c.reason = 'The host, provider library, driver or physical device differs from calibration.';
    else
        % Use the same paired GPU/CPU measurements as nf_compute. A CPU-only
        % microbenchmark from another fixture does not predict this crossover.
        [gpuSec,cpuSec,c.evidence,c.measurementSizes]=nf_compute_estimate( ...
            nf_resource_value(cal,'dispatch',struct([])),c.id,precision,dims,op,family);
        c.estimatedSeconds=gpuSec; c.eligible=positive(gpuSec) && positive(cpuSec) && gpuSec<cpuSec;
        if c.eligible, c.reason='Qualified vendor operation is faster on the matching host-to-host fixture.';
        else, c.reason='Comparable qualified timings do not establish a speed advantage.'; end
    end
    choice.candidates(end+1,1) = c;
end
rows = choice.candidates;
times = [rows.estimatedSeconds]; eligible = [rows.eligible] & isfinite(times) & times>0;
% Qualified GEMMs have already beaten their own paired CPU reference.
% Rank those providers first, then use the independent CPU timing if present.
gpuWinners=find(eligible & ~strcmp({rows.id},'cpu'));
if ~isempty(gpuWinners) || eligible(1)
    if isempty(gpuWinners), winner=cpu;
    else, [~,i]=min(times(gpuWinners)); winner=rows(gpuWinners(i)); end
    choice.id=winner.id; choice.estimatedSeconds=winner.estimatedSeconds;
    choice.status='estimated'; choice.reason=winner.reason;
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

function [seconds,evidence,sizes] = estimate(cal,id,op,precision,n)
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
