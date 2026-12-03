function job=nf_compute_job(op,varargin)
% NF_COMPUTE_JOB  Describe operand layout and memory without allocating the result.
% The timing key includes the adapter's operation, precision, family and exact
% dimensions. Unsupported signatures use the interpreter, including native errors.
job=[];
if isempty(varargin), return; end
a=varargin{1};
if ~any(strcmp(class(a),{'single','double'})) || issparse(a) || isempty(a), return; end
w=4+4*isa(a,'double'); sz=size(a); precision=class(a);
req={op}; family=''; shape=sz; k=numel(varargin); n=numel(a);
switch op
    case {'permute','ipermute'}
        if k==2, job=nf_compute_permute_job(op,a,varargin{2}); end
        return
    case 'mtimes'
        if k~=2, return; end
        b=varargin{2};
        if ~same_type(b,precision) || ~ismatrix(a) || ~ismatrix(b) || ...
                isscalar(a) || isscalar(b) || size(a,2)~=size(b,1), return; end
        dims=[size(a,1) size(b,2) size(a,2)]; counts=[n numel(b) prod(dims(1:2))];
        if prod(dims)>flintmax, return; end
        shape=dims(1:2);
        if isreal(a) && isreal(b)
            device=w*sum(counts); host=w*counts(3); largest=w*max(counts); op='gemm';
        else
            % Interleaved and split-complex interpreters have different staging
            % needs. Reserve all split planes plus reusable vendor packing and
            % the host result. A mixed operation also widens the real operand.
            family=[signal_kind(a) '-' signal_kind(b)]; op='cgemm';
            device=2*w*sum(counts); largest=2*w*max(counts); host=3*device+largest;
        end
        req={op};
    case {'fft','ifft'}
        if k>3 || (k>1 && ~isempty(varargin{2}) && ~positive_integer(varargin{2})), return; end
        dim=find(sz~=1,1); if isempty(dim), dim=1; end
        if k==3
            if ~positive_integer(varargin{3}), return; end
            dim=double(varargin{3});
        end
        if dim>numel(sz), return; end
        in=sz(dim); len=in;
        if k>1 && ~isempty(varargin{2}), len=double(varargin{2}); end
        if len<=1, return; end
        batch=n/in; stride=prod(sz(1:dim-1));
        dims=[len batch stride in]; family=signal_kind(a); shape(dim)=len;
        count=len*batch;
        % Packing/reordering, split/interleaved conversion, native staging,
        % output unpacking and symmetry checks can coexist with the inputs.
        largest=2*w*count; device=2*largest; host=9*largest+2*w*n;
    case {'fft2','ifft2'}
        if k~=1 && k~=3, return; end
        out=sz(1:2);
        if k==3
            for j=1:2
                if ~positive_integer(varargin{j+1}), return; end
                out(j)=double(varargin{j+1});
            end
        end
        if any(out<=1), return; end
        pages=prod(sz(3:end)); dims=[out pages sz(1:2)]; shape(1:2)=out;
        if strcmp(op,'fft2'), req={'fft'}; else, req={'ifft'}; end
        family=signal_kind(a); count=max(out(1)*max(out(2),sz(2))*pages,n);
        largest=2*w*count; device=2*largest; host=11*largest;
    case 'conv'
        if k<2 || k>3, return; end
        b=varargin{2};
        if ~same_type(b,precision) || ~isvector(a) || ~isvector(b) || isscalar(a) || isscalar(b), return; end
        % Mixed-orientation full convolutions have changed across MATLAB releases.
        % Keep native semantics for those inputs and for empty valid intervals.
        if isrow(a)~=isrow(b), return; end
        mode='full'; if k==3, mode=varargin{3}; end
        if ~ischar(mode) || ~any(strcmp(mode,{'full','same','valid'})), return; end
        nb=numel(b); len=n+nb-1;
        if strcmp(mode,'same'), no=n; elseif strcmp(mode,'valid'), no=n-nb+1; else, no=len; end
        if no<1, return; end
        dims=[n nb]; req={'fft','ifft'}; family=[mode '-' signal_kind(a) '-' signal_kind(b)];
        shape=[no 1]; if isrow(a), shape=[1 no]; end
        transform=2^nextpow2(len); largest=4*w*transform; device=2*largest; host=10*largest;
    case 'hilbert'
        if exist('hilbert','file') || exist('hilbert','builtin'), job=nf_compute_hilbert_job(varargin{:}); end
        return
    case 'svdvals'
        if k~=1 || ~ismatrix(a) || ~isreal(a) || min(sz)<=1, return; end
        dims=sz; shape=[min(sz) 1]; family='values'; largest=w*n;
        device=largest+w*min(sz); host=3*largest+w*min(sz);
    case {'chol','trsm'}
        if ~ismatrix(a) || sz(1)~=sz(2) || ~isreal(a) || isscalar(a), return; end
        if strcmp(op,'chol')
            if k>2, return; end
            family='upper'; if k==2, family=varargin{2}; end
            dims=sz(1); largest=w*n; device=largest+4; host=4*largest;
        else
            if k~=3, return; end
            b=varargin{2}; family=varargin{3};
            if ~same_type(b,precision) || ~ismatrix(b) || ~isreal(b) || size(b,1)~=sz(1), return; end
            shape=size(b); dims=[sz(1) size(b,2)]; largest=w*max(n,numel(b)); device=w*(n+2*numel(b)); host=4*device;
        end
        if ~ischar(family) || ~any(strcmp(family,{'upper','lower'})), return; end
    otherwise, return
end
if any(dims>double(intmax('int32'))) || max([host device largest])>flintmax, return; end
job=struct('operation',op,'precision',precision,'family',family,'dims',dims,'requiredOps',{req}, ...
    'outputShape',shape,'largestBytes',largest,'deviceBytes',device,'outputBytes',host);
end

function yes=positive_integer(x)
% Accept a finite scalar, exactly representable as a BLAS/FFT int dimension.
yes=isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x) && x>=1 && x==fix(x) && x<=intmax('int32');
end

function yes=same_type(x,t)
% Sparse arrays, subclasses and empty operands keep their interpreter semantics.
yes=strcmp(class(x),t) && ~issparse(x) && ~isempty(x);
end

function kind=signal_kind(a)
% Complex packing and real-input symmetry reconstruction have distinct costs.
if isreal(a), kind='real'; else, kind='complex'; end
end
