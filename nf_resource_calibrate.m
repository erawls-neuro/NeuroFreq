function cal = nf_resource_calibrate(inventory,policy,progress)
% NF_RESOURCE_CALIBRATE  Time host and vendor implementations of NF operations.
% cal.measurements records the host's copy, GEMM and FFT fixtures. cal.dispatch
% records end-to-end timings and reference checks by library, device, precision,
% operation and workload. Geometry includes batch, layout or direction as needed.
% NF does not change the caller's random stream.
if nargin < 2, policy = struct(); end
if nargin < 3, progress=@() []; end
if ~isstruct(inventory) || ~isscalar(inventory) || ~isstruct(policy) || ~isscalar(policy)
    error('NF:resource:Calibration','Expected scalar inventory and policy structures.');
end
if isfield(policy,'disabledDevices'), disabled = policy.disabledDevices; else, disabled = {}; end
if ~iscellstr(disabled), error('NF:resource:DisabledDevices','disabledDevices must be a cell array of device IDs.'); end
template = struct('id','','operation','','precision','','n',0,'shape',[],'complex',false,'dimension',[], ...
    'seconds',NaN, ...
    'correct',false,'scope','host-to-host','repetitions',5,'byteCopy',false,'message','');
cal = struct('schemaVersion',2,'runtime',version,'architecture',computer, ...
    'measurements',repmat(template,0,1),'notes',{{}}, ...
    'timing','CPU fixtures: median of five after warmup. Vendor comparisons: median of three after warmup, host to host, including dispatch probes and finite checks.', ...
    'qualification','Fixture correctness only; no scientific bitwise qualification.');
try, cal.blas = version('-blas'); catch, cal.blas = ''; end
cal.fftContext = nf_resource_fft_context();
cal.hilbertSource=which('hilbert');
cal.gatewayKey=''; cal.dispatch=struct([]);
cal.routingSeconds=struct('liveChecks',NaN,'rankSingle',NaN,'rankDouble',NaN);
if ~isfield(policy,'memoryFraction'), policy.memoryFraction=.8; end
policy.disabledDevices=disabled;
cal.threadEnvironment = {getenv('OMP_NUM_THREADS'),getenv('OPENBLAS_NUM_THREADS'),getenv('MKL_NUM_THREADS')};
types = {'single','double'};
operations={'copy','gemm','fft'};
if ~any(strcmp(disabled,'cpu'))
    for oi = 1:numel(operations)
        op = operations{oi};
        switch op
            case 'copy', sizes = [4096 65536 1048576];
            case 'gemm', sizes = [32 96 256];
            case 'fft',  sizes = [256 1000 4096];
        end
        for ti = 1:numel(types)
            for n = sizes
                progress();
                item = template; item.id = 'cpu'; item.operation = op;
                item.precision = types{ti}; item.n = n; item.byteCopy = strcmp(op,'copy');
                [item.shape,item.complex,item.dimension] = fixture_shape(op,n);
                try
                    if strcmp(op,'fft')
                        [item.seconds,item.correct] = fft_case(n,item.precision);
                    else
                        [item.seconds,item.correct] = cpu_case(op,n,item.precision);
                    end
                    if ~item.correct
                        cal.notes{end+1} = sprintf('CPU %s %s %d failed its reference comparison.',op,item.precision,n);
                    end
                catch err
                    item.message = err.message;
                    cal.notes{end+1} = sprintf('CPU %s %s %d: %s',op,item.precision,n,err.message);
                end
                cal.measurements(end+1,1) = item;
            end
        end
    end
end
if ~nf_resource_value(policy,'useAccelerators',true), return; end
try
    providers=nf_resource_value(inventory,'providers',struct([]));
    if isempty(providers), return; end
    if exist('OCTAVE_VERSION','builtin') && isempty(which('hilbert')) && ...
            any(arrayfun(@(v) all(ismember({'fft','ifft'},v.executionOps)),providers))
        % Startup can precede nf_run's normal signal-package scope. Load an
        % already installed reference for calibration and restore the path.
        previousPath=path; restore=onCleanup(@() path(previousPath)); %#ok<NASGU>
        try
            pkg('load','signal'); cal.hilbertSource=which('hilbert');
        catch
            cal.notes{end+1}='Hilbert qualification requires the installed Octave signal package.';
        end
    end
    probe=tic;
    [gateway,cal.gatewayKey]=nf_vendor_gateway('current');
    if isempty(gateway), return; end
    [host,live]=nf_compute_live(inventory,gateway,policy);
    if ~nf_compute_environment_matches(inventory,host,cal)
        cal.notes{end+1}='Host or thread allocation changed before vendor qualification.';
        return
    end
    valid=arrayfun(@(g) nf_compute_same_gpu(inventory,g),live);
    elapsed=toc(probe); cal.routingSeconds.liveChecks=elapsed;
    refresh=@() nf_compute_live(inventory,gateway,policy);
    [cal.dispatch,notes]=nf_compute_calibrate(live(valid),gateway,policy,progress,elapsed,host.memory.availableBytes,refresh);
    cal.notes=[cal.notes(:);notes(:)]';
    for k=find(valid(:)).'
        [additional,extraNotes]=nf_compute_calibrate_operations(live(k),gateway,policy,progress,elapsed,host.memory.availableBytes,refresh);
        cal.dispatch=[cal.dispatch additional]; cal.notes=[cal.notes(:);extraNotes(:)]';
    end
    if ~isempty(cal.dispatch)
        for kind={'single','double'}
            ix=find([cal.dispatch.correct] & strcmp({cal.dispatch.precision},kind{1}));
            if isempty(ix), continue; end
            % Time the production score lookup across all provider IDs using
            % this profile's actual fixtures. Use the median of three shapes.
            samples=ix(round(linspace(1,numel(ix),3))); times=zeros(1,3);
            for j=1:3
                t=tic;
                for a=1:numel(providers)
                    r=cal.dispatch(samples(j));
                    nf_compute_estimate(cal.dispatch,providers(a).id,kind{1},r.dims,r.operation,r.family);
                end
                times(j)=toc(t);
            end
            cost=median(times);
            if strcmp(kind{1},'single'), cal.routingSeconds.rankSingle=cost; else, cal.routingSeconds.rankDouble=cost; end
            for j=ix, cal.dispatch(j).seconds=cal.dispatch(j).seconds+cost; end
        end
    end
catch err
    cal.notes{end+1}=['Vendor operation calibration: ' err.message];
end
end

function [shape,isComplex,dim] = fixture_shape(op,n)
% Express the benchmark size as input dimensions and identify the transformed
% dimension for batched FFTs. A GEMM size denotes a square matrix order.
isComplex=false; dim=[];
switch op
    case 'copy', shape=[n 1];
    case 'gemm', shape=[n n];
    case 'fft', shape=[n 8]; isComplex=true; dim=1;
end
end

function [seconds,correct] = fft_case(n,precision)
% Eight differently weighted dense complex signals, with an analytic DFT.
% DC, quarter-rate and Nyquist tones have exact binary samples. A distinct
% off-origin impulse per column supplies phase at every output frequency.
% Validation uses a scale- and precision-dependent forward-error bound.
%
% Return the median elapsed time in seconds with a correctness flag. Known frequency
% bins in all eight columns test both transform orientation and complex scaling.
k=(0:n-1)'; quarter=[1;1i;-1;-1i];
amplitude=(1:8)/8;
dc=(1+1i)*amplitude;
sinusoid=(1-2i)*amplitude;
nyquist=(2+1i)*amplitude;
impulse=(1+1i)*(9:-1:2)/4;
offset = 2:9;
input=cast(ones(n,1)*dc + quarter(mod(k,4)+1)*sinusoid + (-1).^k*nyquist,precision);
locations=sub2ind([n 8],offset+1,1:8);
input(locations)=input(locations)+cast(impulse,precision);
angle=(-2*pi/n)*mod(k*offset,n);
expected=bsxfun(@times,exp(1i*angle),impulse);
expected(1,:)=expected(1,:)+n*dc;
expected(1+n/4,:)=expected(1+n/4,:)+n*sinusoid;
expected(1+n/2,:)=expected(1+n/2,:)+n*nyquist;
% l1(input) bounds every DFT coefficient. The factor allows rounding at
% successive FFT stages and covers both radix-2 and composite lengths.
tol=16*double(eps(precision))*ceil(log2(n))*sum(abs(double(input)),1);
correct=true; times=zeros(1,5);
for pass=0:5
    started=tic;
    observed=fft(input,[],1);
    elapsed=toc(started);
    if pass, times(pass)=elapsed; end
    correct=correct && isa(observed,precision) && isequal(size(observed),[n 8]) && ...
        all(max(abs(double(observed)-expected),[],1)<=tol);
end
seconds=median(times);
correct=correct && isfinite(seconds) && seconds>0;
end

function [seconds,correct] = cpu_case(op,n,precision)
% Construct deterministic inputs in the target precision, check the expected result,
% and report a positive finite median time in seconds.
if strcmp(op,'copy'), count = n; else, count = n*n; end
indices = (0:count-1)';
a = cast((mod(indices*17+3,31)-15)/16,precision);
if strcmp(op,'copy')
    if strcmp(precision,'single')
        rawType='uint32';
        words=uint32(hex2dec({'00000000';'80000000';'7F800000';'FF800000';'7FC00035';'00000001';'80000001';'BF800000'}));
    else
        rawType='uint64';
        hi=uint64(hex2dec({'00000000';'80000000';'7FF00000';'FFF00000';'7FF80000';'00000000';'80000000';'BFF00000'}));
        lo=uint64([0;0;0;0;53;1;1;0]);
        words=bitor(bitshift(hi,32),lo);
    end
    a(1:8)=typecast(words,precision);
    expected = a; expectedWords = typecast(a(:),rawType);
    % Separate indexed writes force a physical copy under copy-on-write.
    split = floor(n/2);
else
    a = reshape(a,n,n);
    b = reshape(cast((mod(indices*29+7,37)-18)/16,precision),n,n);
    % Independent exact reference: all fixture products and sums fit in a
    % single significand, so the ordered outer-product sum is exact.
    expected = zeros(n,n);
    for k = 1:n
        expected = expected + bsxfun(@times,double(a(:,k)),double(b(k,:)));
    end
    expected = cast(expected,precision);
end
times = zeros(1,5);
correct = true;
for pass = 0:5
    if strcmp(op,'copy')
        out = zeros(size(a),precision);
        started = tic;
        out(1:split) = a(1:split);
        out(split+1:n) = a(split+1:n);
        elapsed = toc(started);
    else
        started = tic;
        out = a*b;
        elapsed = toc(started);
    end
    if pass, times(pass) = elapsed; end
    correct = correct && isa(out,precision) && isequal(size(out),size(expected));
    if strcmp(op,'copy')
        correct = correct && isequal(typecast(out(:),rawType),expectedWords);
    else
        correct = correct && isequal(out,expected);
    end
end
seconds = median(times);
correct = correct && isfinite(seconds) && seconds>0;
end
