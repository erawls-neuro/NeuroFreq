function check_pocl_operations(root,folder)
% CHECK_POCL_OPERATIONS  Exercise real vendor FFT and OpenCL BLAS through NF.
% The caller owns this temporary instrumented checkout and fresh profile. A
% CPU OpenCL device is exposed only in this test build. Qualify each provider
% normally, then override only timing in the disposable snapshot to assert a
% specific scientific route regardless of CPU/GPU hardware speed.
addpath(root,fullfile(root,'private'),fullfile(root,'tests'), ...
    fullfile(root,'native','tests','scientific_dispatch'),fullfile(root,'timefrequency'), ...
    fullfile(root,'helpers','robustarithmetic'),fullfile(root,'timefrequency','hnf_timefrequency'));
if exist('OCTAVE_VERSION','builtin'), pkg('load','signal'); end
c=nf_resources('ConfigDir',folder);
fftId='clfft-test-pocl-cpu'; blasId='clblast-test-pocl-cpu';
assert(any(strcmp(fftId,{c.inventory.providers.id})),c.vendorGatewayStatus);
test_nf_compute_operations(folder,fftId);
f=fopen(c.settingsFile,'at'); assert(f>=0);
fprintf(f,'\npolicy.allowNonBitwiseOperations=true;\npolicy.allowNonBitwiseGemm=true;\n'); fclose(f);
saved=load(c.snapshotFile,'record'); record=saved.record;
rows=record.calibration.dispatch;
for k=find([rows.correct] & ismember({rows.id},{fftId,blasId}))
    record.calibration.dispatch(k).seconds=.001;
    record.calibration.dispatch(k).cpuSeconds=1000;
end
save(c.snapshotFile,'record','-v7');
c=nf_resources('ConfigDir',folder);
check_scientific_fft(fftId);
% CLBlast is optional and independent from clFFT. If both are installed, use
% the public MEX on rectangular upper/lower cases and verify singular failure.
[gateway,key]=nf_vendor_gateway('prepare',root,folder,[]);
assert(~isempty(key)); devices=gateway('probe'); hit=find(strcmp(blasId,{devices.id}));
if isempty(hit), return; end
ops=devices(hit).executionOps;
for kind={'single','double'}
    t=kind{1};
    x=reshape(cast(sin((1:256^2)*.137),t),256,256);
    x(17)=0;
    if any(strcmp('permute',ops))
        [v,route]=nf_compute('permute',x,[2 1]); assert(strcmp(route.id,blasId),route.reason);
        assert(isequal(v,x.'));
        x(2)=-cast(0,t); [v,route]=nf_compute('permute',x,[2 1]);
        assert(strcmp(route.id,'cpu') && isinf(1/v(1,2)) && 1/v(1,2)<0);
    end
    if any(strcmp('cgemm',ops))
        % The built-in rectangular fixture is [M N K]=[64 16 32]. Check
        % all three mathematical domains against the actual host multiply.
        a=reshape(cast(sin((1:2048)*.23),t),64,32); b=reshape(cast(cos((1:512)*.17),t),32,16);
        for pattern=1:3
            aa=a; bb=b;
            if pattern~=2, aa=complex(a,a.^2); end
            if pattern~=3, bb=complex(b,-b.^3); end
            ref=aa*bb; [v,route]=nf_compute('mtimes',aa,bb);
            assert(strcmp(route.id,blasId),route.reason);
            assert(isequal(size(v),[64 16]) && isa(v,t) && norm(double(v-ref),'fro')<32*eps(t)*norm(double(ref),'fro'));
        end
    end
    if ~any(strcmp('trsm',ops)), continue; end
    b=cast(reshape(sin((1:256)*.31),32,8),t);
    for lower=[true,false]
        a=cast(reshape(cos((1:1024)*.19),32,32)/32,t);
        if lower, a=tril(a); side='lower'; else, a=triu(a); side='upper'; end
        a=a+2*eye(32,t);
        [v,route]=nf_compute('trsm',a,b,side); assert(strcmp(route.id,blasId),route.reason);
        assert(norm(double(a*v-b),'fro')<=64*double(eps(t))*norm(double(b),'fro'));
    end
    a(7,7)=0; failed=false;
    try, v=gateway('trsm',blasId,a,b,side,2^27); catch err, failed=~isempty(strfind(err.message,'triangular diagonal')); end
    assert(failed);
end
fprintf('PASS CLBlast qualified operations: %s.\n',strjoin(ops,', '));
end
