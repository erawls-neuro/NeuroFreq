function out=nf_compute_hilbert_execute(gateway,id,job,args,budget)
% NF_COMPUTE_HILBERT_EXECUTE  Analytic signal from one pair of vendor transforms.
% Both DFTs use consecutive columns on the same device. The negative
% frequencies vanish, the strictly positive bins double, and DC and the
% even-length Nyquist bin have unit gain. The inverse includes its 1/N.
% This reconstructs the complex analytic signal, including original phase.
n=job.dims(1); batch=job.dims(2); in=job.dims(4);
x=reshape(args{1},in,batch);
if n<in, x=x(1:n,:); elseif n>in, x(n,batch)=0; end
s=gateway('fft',id,x,budget);
if ~isa(s,class(x)) || ~isequal(size(s),[n batch]) || ~all(isfinite(s(:)))
    error('NF:compute:Hilbert','Vendor forward FFT returned invalid analytic-signal coefficients.');
end
s(1,:)=real(s(1,:));
positive=2:floor((n+1)/2);
s(positive,:)=2*s(positive,:);
if mod(n,2)==0, s(n/2+1,:)=real(s(n/2+1,:)); end
s(floor(n/2)+2:end,:)=0;
if ~any(any(s(positive,:)))
    % At pure DC/Nyquist the output can be real, with provider-specific
    % complex storage and signed-zero behavior. Preserve the host result.
    error('NF:compute:Hilbert','Only DC or Nyquist energy; using the interpreter reference.');
end
out=gateway('ifft',id,s,budget);
if ~isa(out,class(x)) || ~isequal(size(out),[n batch])
    error('NF:compute:Hilbert','Vendor inverse FFT returned invalid analytic-signal dimensions or class.');
end
out=reshape(out,job.outputShape);
end
