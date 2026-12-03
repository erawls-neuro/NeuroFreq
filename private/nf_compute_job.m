function j=nf_compute_job(op,a,b)
% NF_COMPUTE_JOB  Normalize a supported array operation without allocating it.
% Return [] for unsupported or malformed signatures so the CPU implementation
% supplies its ordinary result or error. Counts include input/output buffers.
j=[];
if isempty(a) || issparse(a) || ~isnumeric(a) || ~any(strcmp(class(a),{'single','double'}))
    return
end
precision=class(a); cx=~isreal(a); width=(4+4*strcmp(precision,'double'))*(1+cx);
if strcmp(op,'mtimes')
    if cx || ~strcmp(class(b),precision) || ~isreal(b) || issparse(b) || ~ismatrix(a) || ...
            ~ismatrix(b) || isempty(b) || size(a,2)~=size(b,1) || isscalar(a) || isscalar(b)
        return
    end
    dims=[size(a,1) size(b,2) size(a,2)];
    shape=dims(1:2); order=[]; operation='gemm';
    lengths=[numel(a) numel(b) prod(shape)];
    % The benchmark is real dense multiplying with all operands in host RAM.
    % Group square-ish and highly rectangular products separately.
    if max(dims)>2*min(dims), family='rectangular'; else, family='square'; end
    work=prod(dims); % scalar products, proportional to multiply-add work
else
    if ~isnumeric(b) || ~isreal(b) || ~isvector(b) || issparse(b) || ...
            numel(b)<ndims(a) || numel(b)>16, return; end
    order=double(b(:).');
    if ~isequal(sort(order),1:numel(order)), return; end
    if strcmp(op,'ipermute'), inverse(order)=1:numel(order); order=inverse; end
    dims=size(a); dims(end+1:numel(order))=1;
    if isequal(find(dims>1),order(dims(order)>1)), return; end % reshape only
    shape=dims(order); operation='permute'; lengths=[numel(a) numel(a)];
    first=find(dims>1,1);
    ordered=order(dims(order)>1);
    if ordered(1)==first, family='block'; else, family='strided'; end
    work=numel(a)*width;
end
% The cross-generation kernel ABI uses unsigned 32-bit byte offsets. Drop
% larger inputs here, before writing any multi-gigabyte staging files.
if ~isfinite(work) || work>flintmax || max(lengths)*width>double(intmax('uint32')), return; end
j=struct('operation',operation,'precision',precision,'complex',cx,'family',family, ...
    'width',width,'dims',dims,'order',order,'shape',shape,'work',work, ...
    'largestBytes',max(lengths)*width,'deviceBytes',sum(lengths)*width, ...
    'outputBytes',lengths(end)*width);
end
