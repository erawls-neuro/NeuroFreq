function test_nf_analytic_signal()
% TEST_NF_ANALYTIC_SIGNAL  Validate the analytic projection independently of a GPU.
% A complete-period oscillator has a known analytic phase. Its DC and even
% Nyquist terms survive unchanged. The reference toolbox also checks cropped
% and padded row/column conventions. The callback models a complex FFT ABI.
root=fileparts(fileparts(mfilename('fullpath'))); oldPath=path;
restore=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(root,fullfile(root,'private'));
if exist('OCTAVE_VERSION','builtin'), pkg('load','signal'); end
for precision={'single','double'}
    kind=precision{1};
    for n=[31 32]
        t=(0:n-1)'; theta=2*pi*3*t/n+[.31,1.17];
        fixed=repmat([-.27 .15],n,1);
        if mod(n,2)==0, fixed=fixed+(-1).^t*[.23 -.37]; end
        x=cast(fixed+cos(theta),kind); truth=fixed+exp(1i*theta);
        job=nf_compute_hilbert_job(x);
        z=nf_compute_hilbert_execute(@transform,'fixture',job,{x},1e7);
        assert(isequal(size(z),size(x)) && isa(z,kind));
        assert(max(abs(double(z(:))-truth(:)))<50*eps(kind));
        if exist('hilbert','file') || exist('hilbert','builtin')
            for signal={x(:,1).',x}
                a=signal{1};
                for outLength=[n-4 n+3]
                    job=nf_compute_hilbert_job(a,outLength);
                    y=nf_compute_hilbert_execute(@transform,'fixture',job,{a,outLength},1e7);
                    yref=hilbert(a,outLength);
                    assert(isa(y,class(yref)) && isequal(size(y),size(yref)));
                    assert(max(abs(y(:)-yref(:))) < 64*eps(kind));
                end
            end
        end
    end
end
assert(isempty(nf_compute_hilbert_job(complex(x,x))) && isempty(nf_compute_hilbert_job(x,2)));
end

function y=transform(op,~,x,~)
% The vendor ABI transforms contiguous columns and normalizes its inverse.
switch op
    case 'fft', y=fft(x,[],1);
    case 'ifft', y=ifft(x,[],1);
    otherwise, error('NF:Test','Unexpected analytic-signal operation.');
end
end
