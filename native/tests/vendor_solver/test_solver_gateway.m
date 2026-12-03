function test_solver_gateway()
% TEST_SOLVER_GATEWAY  Check MEX inputs and outputs with the synthetic GPU ABI.
% run.sh sets up numerical libraries and matching driver devices in a fresh
% interpreter. References use the host Cholesky, triangular solve and SVD.
g=hnf_vendor_gpu_mex('probe');
for pair={{'cusolver','cublas'},{'rocsolver','rocblas'}}
    pair=pair{1}; sol=g(strcmp({g.backend},pair{1})); blas=g(strcmp({g.backend},pair{2}));
    assert(numel(sol)==2 && numel(blas)==2 && any(strcmp(sol(2).executionOps,'chol')) && ...
        any(strcmp(sol(2).executionOps,'svdvals')) && any(strcmp(blas(2).executionOps,'trsm')));
    for kind={'single','double'}
        A=cast([4 2 0;2 5 2;0 2 5],kind{1});
        B=cast([2 8;4 12;8 16],kind{1});
        a=cast([1 2 3;4 -2 0;0 1 5;-3 4 2;1 0 -1],kind{1});
        ref=svd(a); observed=hnf_vendor_gpu_mex('svdvals',sol(2).id,a,2^25);
        assert(isa(observed,kind{1}) && isequal(size(observed),[3 1]) && ...
            norm(ref-observed)<=64*eps(kind{1})*max(ref));
        d=diag(cast([1 0 1],kind{1})); assert(isequal(hnf_vendor_gpu_mex('svdvals',sol(2).id,d,2^25),[1;1;0]));
        expect_error(@() hnf_vendor_gpu_mex('svdvals',sol(2).id,a.',2^25));
        expect_error(@() hnf_vendor_gpu_mex('svdvals',sol(2).id,a,300));
        for triangle={'upper','lower'}
            side=triangle{1}; T=chol(A,side);
            gpu=hnf_vendor_gpu_mex('chol',sol(2).id,A,side,2^25);
            assert(isequal(gpu,T) && isa(gpu,kind{1}));
            soln=hnf_vendor_gpu_mex('trsm',blas(2).id,T,B,side,2^25);
            assert(isa(soln,kind{1}) && isequal(soln,T\B));
            z=A; z(2,2)=-1; expect_error(@() hnf_vendor_gpu_mex('chol',sol(2).id,z,side,2^25));
            expect_error(@() hnf_vendor_gpu_mex('chol',sol(2).id,A,side,300));
            z=T; z(1,1)=0; expect_error(@() hnf_vendor_gpu_mex('trsm',blas(2).id,z,B,side,2^25));
        end
    end
end
fprintf('PASS production MEX POTRF/TRSM/GESVD with simulated CUDA and ROCm libraries in %s.\n',version);
end

function expect_error(operation)
% Request the result to test the provider error instead of the MEX nargout check.
ok=false;
try
    value=operation(); %#ok<NASGU>
catch e
    ok=strcmp(e.identifier,'NeuroFreq:VendorGPU');
end
assert(ok);
end
