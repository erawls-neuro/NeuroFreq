function test_vendor_protocol(entry)
% TEST_VENDOR_PROTOCOL  Check native operation metadata and mxArray storage.
% Call with a test-only MEX handle linked to protocol_fixture.cpp. The fixture
% tags input/output planes and shapes so the different complex-storage ABIs
% can be checked without installing commercial math libraries or a GPU.
assert(strcmp(entry('abi'),'nf-vendor-math-v2'));
rows=entry('probe');
g=rows(strcmp({rows.backend},'cufft')); assert(isequal(g.executionOps,{'fft','ifft'}));
s=rows(strcmp({rows.backend},'cusolver')); assert(isequal(s.executionOps,{'chol','svdvals'}));
t=rows(strcmp({rows.backend},'cublas')); assert(isequal(t.executionOps,{'gemm','cgemm','trsm'}));
p=rows(strcmp({rows.backend},'cutensor')); assert(isequal(p.executionOps,{'permute'}));
for kind={'single','double'}
    R=cast(reshape(1:12,[3 4]),kind{1}); I=cast(-2*R,kind{1});
    B=reshape(cast(1:8,kind{1}),[4 2]);
    X=complex(R,I); Y=complex(B,2*B+1);
    for pair={{X,B},{R,Y},{X,Y}}
        args=pair{1}; out=entry('cgemm',t.id,args{:},1e5);
        assert(isequal(out,args{1}*args{2}) && isa(out,kind{1}));
    end
    for direction={'fft','ifft'}
        sign=1-2*strcmp(direction{1},'ifft');
        for x={R,complex(R,I)}
            in=x{1};
            out=entry(direction{1},g.id,in,1e5);
            want=complex(real(in)+cast(0:3,kind{1}),imag(in)+sign*cast((1:3)',kind{1}));
            assert(isequal(out,want) && isa(out,kind{1}));
        end
    end
end
A=reshape(1:9,[3 3]); B=reshape(1:6,[3 2]);
assert(isequal(entry('chol',s.id,A,'lower',1e5),tril(A)));
assert(isequal(entry('chol',s.id,A,'upper',1e5),triu(A)));
assert(isequal(entry('svdvals',s.id,B,1e5),diag(B)));
assert(isequal(entry('trsm',t.id,A,B,'lower',1e5),B+1));
X=reshape(1:24,[2 3 4]);
for order={[3 1 2],uint8([4 2 1 3]),int16([2 1 3]')}
    v=order{1}; assert(isequal(entry('permute',p.id,X,v,1e5),permute(X,double(v(:)'))));
end
for args={{'fft',t.id,B},{'fft',g.id,B,1},{'chol',s.id,-A,'upper'}, ...
          {'trsm',t.id,A,B,'diagonal'},{'permute',p.id,X,[1 1 3]}, ...
          {'permute',p.id,X,[1 2 NaN]},{'svdvals',s.id,B.'},{'fft',g.id,sparse(B)}}
    caught=false; try, bad=entry(args{1}{:}); catch err, caught=strcmp(err.identifier,'NeuroFreq:VendorGPU'); end %#ok<NASGU>
    assert(caught,'Invalid matrix, unsupported endpoint or insufficient memory was accepted.');
end
% One CUDA UUID covers each of its independently loaded math libraries.
% A different or truncated identity must deny every simulated endpoint.
old=getenv('CUDA_VISIBLE_DEVICES');
restore=onCleanup(@() restore_mask(old)); %#ok<NASGU>
setenv('CUDA_VISIBLE_DEVICES','GPU-01234567-89ab-cdef-0123-456789abcdef');
same=entry('probe'); assert(isequal(sort({same.id}),sort({rows.id})));
setenv('CUDA_VISIBLE_DEVICES','GPU-01234567-89ab-cdef-0123-456789abcdea');
assert(isempty(entry('probe')));
fprintf('PASS MEX operation metadata, split complex planes, triangles, axes and error cleanup.\n');
end

function restore_mask(old)
% Octave setenv(name,'') retains an explicitly empty visibility mask. Restore
% an unrestricted test process without carrying that denial into the next ABI.
if isempty(old) && exist('OCTAVE_VERSION','builtin'), unsetenv('CUDA_VISIBLE_DEVICES');
else, setenv('CUDA_VISIBLE_DEVICES',old); end
end
