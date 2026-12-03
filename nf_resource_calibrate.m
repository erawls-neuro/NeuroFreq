function cal = nf_resource_calibrate(inventory,policy,progress)
% NF_RESOURCE_CALIBRATE  Time CPU fixtures and qualify external GPU kernels.
% cal.dispatch stores production CLI execution and CPU reference times for
% comparable operations, including startup, file I/O and device discovery.
% cal.measurements stores the older warm benchmark timings described below.
% Seconds are warm, host-input-to-host-output wall times. Context construction,
% fixture preparation, buffer setup and validation are outside the timed region.
% A passing fixture checks this calculation only. It does not qualify an NF
% algorithm, alternate accumulator precision, or a floating-point implementation.
%
% Store measured seconds, operation, precision, shape and correctness alongside device
% identity. NF can use a measurement for selection only when the corresponding
% operation and current environment still qualify.
% The initializer supplies an optional heartbeat between bounded worker calls
% so other processes can wait for a healthy multi-GPU first use.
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
cal = struct('schemaVersion',1,'runtime',version,'architecture',computer, ...
    'measurements',repmat(template,0,1),'notes',{{}}, ...
    'timing','Warm median, five synchronous calls after one warmup. Setup and validation excluded.', ...
    'qualification','Fixture correctness only; no scientific bitwise qualification.');
try, cal.blas = version('-blas'); catch, cal.blas = ''; end
cal.fftContext = nf_resource_fft_context();
cal.worker = ''; cal.workerKey = ''; cal.dispatch=struct([]);
if ~isfield(policy,'memoryFraction'), policy.memoryFraction=.8; end
if isfield(policy,'worker'), cal.worker = policy.worker; end
cal.threadEnvironment = {getenv('OMP_NUM_THREADS'),getenv('OPENBLAS_NUM_THREADS'),getenv('MKL_NUM_THREADS')};
types = {'single','double'};
gpuOperations = {'copy','gemm'};    % The external worker supplies these fixtures only.
operations = [gpuOperations {'fft'}];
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
if isfield(policy,'useAccelerators') && ~policy.useAccelerators, return; end
try
    [devices,rows,notes,~,workerPath] = nf_resource_gpus('bench',policy,progress);
    cal.workerKey = nf_resource_worker_key(workerPath);
    if ischar(notes), notes = {notes}; end
    if iscell(notes), cal.notes = [cal.notes(:); notes(:)]'; end
    if ~isempty(cal.workerKey)
        [cal.dispatch,dispatchNotes]=nf_compute_calibrate(devices,workerPath,policy,progress);
        cal.notes=[cal.notes(:);dispatchNotes(:)]';
    end
    fields = fieldnames(template);
    for i = 1:numel(rows)
        row = rows(i);
        if ~all(isfield(row,{'id','operation','precision','n','seconds','correct','scope','repetitions'}))
            cal.notes{end+1} = 'Skipped a GPU measurement with incomplete timing or precision metadata.';
            continue
        end
        if any(strcmp(disabled,row.id)) || isempty(devices) || ~any(strcmp({devices.id},row.id))
            continue
        end
        if ~any(strcmp(row.operation,gpuOperations)) || ~any(strcmp(row.precision,types)) || ...
                ~strcmp(row.scope,'host-to-host') || row.repetitions~=5
            cal.notes{end+1} = 'Skipped a GPU measurement outside the comparable benchmark contract.';
            continue
        end
        item = template;
        for k = 1:numel(fields)
            if isfield(row,fields{k}), item.(fields{k}) = row.(fields{k}); end
        end
        [item.shape,item.complex,item.dimension] = fixture_shape(item.operation,item.n);
        if ~isnumeric(item.seconds) || ~isscalar(item.seconds) || ~isfinite(item.seconds) || item.seconds<=0
            item.seconds = NaN; item.correct = false;
        end
        if ~item.correct
            cal.notes{end+1} = sprintf('GPU %s %s %s %d: %s',item.id,item.operation,item.precision,item.n,item.message);
        end
        cal.measurements(end+1,1) = item;
    end
catch err
    cal.notes{end+1} = ['GPU calibration: ' err.message];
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
