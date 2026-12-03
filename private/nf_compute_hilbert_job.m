function job=nf_compute_hilbert_job(a,varargin)
% NF_COMPUTE_HILBERT_JOB  Describe a real analytic-signal transform.
% The shared MATLAB/Octave contract accepts a real vector or a matrix of
% time-by-channel traces, optionally padded or truncated to n samples. A
% row vector is a single time course. Other forms retain toolbox semantics.
job=[];
if ~ismatrix(a) || ~isreal(a) || isscalar(a) || isempty(a) || ...
        ~any(strcmp(class(a),{'single','double'})) || issparse(a) || numel(varargin)>1
    return
end
shape=size(a); dim=1; if isrow(a), dim=2; end
in=shape(dim); batch=numel(a)/in; n=in;
if ~isempty(varargin) && ~isempty(varargin{1})
    n=varargin{1};
    if ~isnumeric(n) || ~isreal(n) || ~isscalar(n) || ~isfinite(n) || n~=fix(n), return; end
    n=double(n);
end
% N=1 or 2 has no nontrivial positive-frequency bin. The host defines the
% realness of these degenerate cases, even when a complex zero is representable.
if n<=2 || max([n in batch])>double(intmax('int32')), return; end
shape(dim)=n; width=4+4*isa(a,'double');
largest=2*width*n*batch; host=10*largest+width*numel(a);
if host>flintmax, return; end
job=struct('operation','hilbert','precision',class(a),'family','real', ...
    'dims',[n batch 1 in],'requiredOps',{{'fft','ifft'}},'outputShape',shape, ...
    'largestBytes',largest,'deviceBytes',2*largest,'outputBytes',host);
end
