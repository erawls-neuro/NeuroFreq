function job=nf_compute_job(op,a,b)
% NF_COMPUTE_JOB  Describe a full, real, same-class column-major product.
% Dimensions are M,N,K for (M-by-K)*(K-by-N). Each library adapter uses its
% ordinary 32-bit BLAS interface. Unsupported inputs retain interpreter dispatch.
job=[];
if ~strcmp(op,'mtimes') || ~any(strcmp(class(a),{'single','double'})) || ...
        ~strcmp(class(a),class(b)) || ~isreal(a) || ~isreal(b) || issparse(a) || issparse(b) || ...
        ~ismatrix(a) || ~ismatrix(b) || isempty(a) || isempty(b) || ...
        isscalar(a) || isscalar(b) || size(a,2)~=size(b,1)
    return
end
dims=[size(a,1),size(b,2),size(a,2)];
width=4+4*isa(a,'double');
lengths=[numel(a),numel(b),prod(dims(1:2))];
if max(dims)>double(intmax('int32')) || sum(lengths)>flintmax/width || prod(dims)>flintmax, return; end
job=struct('operation','gemm','precision',class(a),'dims',dims,'work',prod(dims), ...
    'largestBytes',width*max(lengths),'deviceBytes',width*sum(lengths),'outputBytes',width*lengths(3));
end
