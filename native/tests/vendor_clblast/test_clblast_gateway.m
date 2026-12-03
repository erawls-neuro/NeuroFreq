function test_clblast_gateway(gateway,id)
% TEST_CLBLAST_GATEWAY  Compare the native column-major GEMM adapter with host BLAS.
% Pass a handle to a compiled vendor gateway and a discovered CLBlast device ID.
% Small exact dyadic cases expose swapped operands and wrong leading dimensions.
% Larger non-dyadic tests use a dot-product roundoff bound in each precision.
% A temporary scheduler mask also checks the in-process gateway on this same
% interpreter; no data buffer or native handle is reused after a denied call.
devices=gateway('probe');
hit=find(strcmp({devices.id},id));
assert(isscalar(hit) && strcmp(devices(hit).backend,'clblast'));
card=devices(hit); assert(~isempty(card.library));
precisions={'single'}; if card.fp64, precisions{end+1}='double'; end
shapes=[3 1 5;1 7 4;17 29 23;257 193 71];
for p=1:numel(precisions)
    precision=precisions{p};
    for i=1:size(shapes,1)
        m=shapes(i,1); n=shapes(i,2); k=shapes(i,3);
        a=cast(reshape(mod(7*(1:m*k),19)-9,m,k),precision);
        b=cast(reshape(mod(5*(1:k*n),23)-11,k,n),precision);
        if i<size(shapes,1)
            expected=a*b; actual=gateway('gemm',id,a,b,2^25);
            assert(isa(actual,precision) && isequal(actual,expected));
        else
            a=a/13; b=b/11;
            actual=gateway('gemm',id,a,b,2^25);
            exact=double(a)*double(b);
            scale=abs(double(a))*abs(double(b));
            bound=(4*k*double(eps(precision)))*max(1,scale);
            assert(isa(actual,precision) && isequal(size(actual),[m n]) && ...
                all(abs(double(actual(:))-exact(:))<=bound(:)));
        end
    end
end
% The adapter requests auxiliary workspace for indirect, padded CLBlast GEMM.
% A budget below even the output allocation must fail using the same device.
failed=false;
try, y=gateway('gemm',id,ones(19,29,'single'),ones(29,13,'single'),16); %#ok<NASGU>
catch, failed=true;
end
assert(failed);
old=getenv('SLURM_JOB_ID');
cleanup=onCleanup(@() restore_slurm(old)); %#ok<NASGU>
setenv('SLURM_JOB_ID','nf-clblast-allocation-test');
masked=gateway('probe'); assert(~any(strcmp({masked.backend},'clblast')));
failed=false;
try, y=gateway('gemm',id,ones(3,'single'),ones(3,'single')); %#ok<NASGU>
catch, failed=true;
end
assert(failed);
fprintf('PASS CLBlast gateway rectangular and precision cases, capacity and scheduler masks.\n');
end

function restore_slurm(old)
% An originally absent mask must also be absent to a POSIX native library.
if isempty(old) && exist('OCTAVE_VERSION','builtin'), unsetenv('SLURM_JOB_ID');
else, setenv('SLURM_JOB_ID',old); end
end
