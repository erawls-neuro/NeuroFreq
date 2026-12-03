function out=nf_compute_execute(gateway,id,job,args,budget)
% NF_COMPUTE_EXECUTE  Apply one qualified operation to ordinary host arrays.
% FFT columns are contiguous and batches remain independent. The same packing,
% padding, readback, validity checks and reconstruction run during qualification.
a=args{1}; op=job.operation;
for k=1:numel(args)
    if isnumeric(args{k}) && ~all(isfinite(args{k}(:))), error('NF:compute:Nonfinite','Nonfinite operands require host execution.'); end
end
switch op
    case {'gemm','cgemm'}
        if strcmp(op,'cgemm')
            % A complex scalar multiply involves two signed sums per output
            % component. For inputs near range limits, preserve host behavior
            % for infinities/cancelling terms and subnormal products.
            b=args{2}; u=max(abs(a(:))); v=max(abs(b(:))); k=job.dims(3);
            if u==0 || v==0 || ~isfinite(u) || ~isfinite(v) || ...
                    double(u)>double(realmax(job.precision))/double(v)/(2*k) || ...
                    double(u)<double(realmin(job.precision))/double(v)
                error('NF:compute:Range','Complex product near the storage range uses the host reference.');
            end
        end
        out=gateway(op,id,a,args{2},budget);
        if strcmp(op,'cgemm') && (isreal(out) || ~any(imag(out(:))))
            error('NF:compute:Realness','Pure-real complex product uses native output semantics.');
        end
    case {'fft','ifft'}
        out=transform(gateway,id,op,a,job.dims(1),job.dims(3),job.dims(4),job.outputShape,budget);
    case {'fft2','ifft2'}
        kernel=job.requiredOps{1}; sz=size(a); outSize=job.outputShape;
        sz(1)=outSize(1);
        first=transform(gateway,id,kernel,a,sz(1),1,size(a,1),sz,budget);
        out=transform(gateway,id,kernel,first,outSize(2),sz(1),sz(2),outSize,budget);
    case 'conv'
        b=args{2}; m=numel(a); n=numel(b); len=m+n-1; nf=2^nextpow2(len);
        % Batch both forward transforms in one call. Full zero-padding gives
        % linear convolution. Crop the valid window after the inverse transform.
        pair=zeros(nf,2,class(a)); pair(1:m,1)=a(:); pair(1:n,2)=b(:);
        spectra=gateway('fft',id,pair,budget);
        value=gateway('ifft',id,spectra(:,1).*spectra(:,2),budget);
        if isreal(a) && isreal(b), value=real(value); end
        first=1;
        if strncmp(job.family,'same-',5), first=floor(n/2)+1;
        elseif strncmp(job.family,'valid-',6), first=n; end
        out=reshape(value(first:first+prod(job.outputShape)-1),job.outputShape);
    case 'hilbert'
        out=nf_compute_hilbert_execute(gateway,id,job,args,budget);
    case 'svdvals'
        if size(a,1)<size(a,2), a=a.'; end
        out=gateway(op,id,a,budget);
        % Rank and condition-number helpers compare the tail with an eps-scaled
        % cutoff. Keep those boundary decisions in the host implementation.
        if ~isreal(out) || any(diff(out)>0) || any(out<0) || out(end)<=16*max(size(a))*eps(class(a))*out(1)
            error('NF:compute:SvdTail','Singular value ordering or rank boundary requires host reference.');
        end
    case 'chol'
        out=gateway(op,id,a,job.family,budget);
        % A factor near numerical rank loss can change scientific decisions.
        % Re-run on the host when its smallest diagonal is near working precision.
        d=diag(out);
        if ~isreal(out) || any(d<=sqrt(32*size(a,1)*eps(class(a)))*sqrt(max(abs(diag(a)))))
            error('NF:compute:CholPivot','Cholesky pivot requires the host reference.');
        end
    case 'trsm'
        if strcmp(job.family,'lower'), active=tril(a); else, active=triu(a); end
        if rcond(active)<=sqrt(eps(class(a))), error('NF:compute:Condition','Ill-conditioned triangular solve requires host reference.'); end
        out=gateway(op,id,a,args{2},job.family,budget);
    case 'permute'
        out=nf_compute_permute_execute(gateway,id,job,args,budget);
end
if ~isa(out,job.precision) || issparse(out) || ~isequal(size(out),size_from_shape(job.outputShape)) || ...
        (any(strcmp(op,{'gemm','trsm','chol','svdvals','permute'})) && ~isreal(out)) || ...
        (~strcmp(op,'permute') && ~all(isfinite(out(:))))
    error('NF:compute:Output','Vendor result has invalid shape, precision or finite range.');
end
end

function out=transform(gateway,id,op,a,n,stride,in,shape,budget)
% Repack a strided axis as contiguous columns. Tail padding or truncation
% precedes the FFT. A packed output can be reshaped back without transposing.
pages=numel(a)/(stride*in);
if stride==1, x=reshape(a,in,[]);
else, x=reshape(permute(reshape(a,stride,in,pages),[2 1 3]),in,[]); end
if n<in, x=x(1:n,:); elseif n>in, x(n,size(x,2))=0; end
% A Hermitian input has a real transform. Ask the original interpreter to
% handle this case so its storage and roundoff-dependent realness are exact.
if isequal(x(1,:),real(x(1,:))) && isequal(x(2:end,:),conj(x(end:-1:2,:)))
    error('NF:compute:Symmetry','Exactly Hermitian input uses the interpreter reference.');
end
y=gateway(op,id,x,budget);
if ~isa(y,class(a)) || ~isequal(size(y),[n size(x,2)])
    error('NF:compute:FFT','Vendor transform returned the wrong shape or precision.');
end
if isreal(x)
    % A transform of real samples has conjugate pairs for either sign. Enforce
    % those identities explicitly so an inverse can recover a real signal.
    y(1,:)=real(y(1,:)); if mod(n,2)==0, y(n/2+1,:)=real(y(n/2+1,:)); end
    half=floor((n-1)/2); y(n:-1:n-half+1,:)=conj(y(2:half+1,:));
end
if stride==1, out=reshape(y,shape);
else, out=reshape(permute(reshape(y,n,stride,pages),[2 1 3]),shape); end
end

function s=size_from_shape(s)
% MATLAB/Octave suppress trailing singleton dimensions in size(A).
while numel(s)>2 && s(end)==1, s(end)=[]; end
end
