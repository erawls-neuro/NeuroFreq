function test_nf_compute_operations(folder,id)
% TEST_NF_COMPUTE_OPERATIONS  Numerical, precision and geometry checks for vendor math.
% With no arguments, exercise production adapters against independent MATLAB
% test doubles. With (profileDirectory,providerId), use an already initialized
% disposable profile to exercise its qualified FFT provider through nf_compute.
root=fileparts(fileparts(mfilename('fullpath'))); old=path; restore=onCleanup(@() path(old)); %#ok<NASGU>
addpath(root,fullfile(root,'private'));
a=reshape(single(sin((1:70)*.31)),[2 7 5]); c=complex(a,a.^2-cos(a));
for op={'fft','ifft'}
    for x={a,c}
        for n=[5 7 12]
            check(op{1},{x{1},n,2});
        end
    end
    check(op{1},{a(1,:),[],2}); check(op{1},{c(:)});
end
for op={'fft2','ifft2'}, check(op{1},{c,4,5}); check(op{1},{a,3,9}); end
u=c(:,:,1); v=complex(real(c(:,:,1)).',a(:,:,1).');
check('mtimes',{u,v}); check('mtimes',{real(u),v}); check('mtimes',{u,real(v)});
for shape={'full','same','valid'}
    for x={a(1:7),c(1:7)}, for b={a(1:4),c(1:4)}
        check('conv',{x{1}(:),b{1}(:),shape{1}});
        check('conv',{x{1}(:).',b{1}(:).',shape{1}});
    end, end
end
A=[2.2 -.3 .23;.21 2 .34;-.38 .2 2.8]; b=reshape(single(sin(1:15)),3,[]);
check('svdvals',{[A;1 .5 .33]}); check('svdvals',{[A;1 .5 .33].'});
for side={'upper','lower'}
    check('chol',{A,side{1}}); check('trsm',{single(A),b,side{1}});
end
% Comparing one-output and two-output behavior matters for robust chol repair.
M=[3 0;0 -1]; [ref,p]=chol(M);
[v,r,p2]=nf_compute('chol',M); assert(isequal(ref,v) && p==p2 && strcmp(r.id,'cpu'));
caught=false; try, nf_compute('chol',M); catch, caught=true; end; assert(caught);
assert(isequal(nf_compute('conv',[1 2],[3;4]),conv([1 2],[3;4])));
assert(isempty(nf_compute_job('chol',sparse(eye(3)))));
assert(isempty(nf_compute_job('trsm',single(A),double(b),'lower')));
g=nf_resource_gpu_record(); g.id='fixture';g.backend='cufft';g.executionOps={'fft','ifft'};g.usable=true;
g.fp64Known=true;g.fp64=true;g.totalBytes=16*2^20;g.freeBytes=g.totalBytes;g.memoryDomain='device';
p=nf_resource_defaults(); args={a,7,2}; progress=@() [];
[good,note]=nf_compute_measure_case(g,@vendor,p,progress,0,2^28,'fft',args);
assert(isempty(note) && good.correct);
[bad,note]=nf_compute_measure_case(g,@wrong_sign,p,progress,0,2^28,'fft',args);
assert(~isempty(note) && ~bad.correct);
j=nf_compute_job('fft',args{:});
assert(isfinite(nf_compute_estimate(good,g.id,'single',j.dims,'fft','real')));
for op={'ifft','fft2','gemm'}
    assert(isnan(nf_compute_estimate(good,g.id,'single',j.dims,op{1},'real')));
end
assert(isnan(nf_compute_estimate(good,g.id,'single',j.dims,'fft','complex')));
assert(isnan(nf_compute_estimate(good,g.id,'single',j.dims+[0 0 1 0],'fft','real')));
if nargin==0, return; end
if exist('OCTAVE_VERSION','builtin') && isempty(which('hilbert'))
    try, pkg('load','signal'); catch, end % Same optional reference scope as nf_run.
end
% The real test changes paired timings only in a disposable benchmark profile.
% Unit correctness, provider libraries, gateway digest and geometry stay intact.
cfg=nf_resources('ConfigDir',folder);
assert(any(strcmp({cfg.inventory.providers.id},id)));
saved=load(cfg.snapshotFile,'record'); untouched=saved.record; record=untouched;
originalSettings=fileread(cfg.settingsFile);
back=onCleanup(@() put_back(cfg,untouched,originalSettings)); %#ok<NASGU>
rows=record.calibration.dispatch; matches=strcmp(id,{rows.id}) & [rows.correct];
assert(any(matches));
for k=find(matches), record.calibration.dispatch(k).seconds=.001; record.calibration.dispatch(k).cpuSeconds=1000; end
save(cfg.snapshotFile,'record','-v7');
f=fopen(cfg.settingsFile,'at'); assert(f>=0); fprintf(f,'\npolicy.allowNonBitwiseOperations=true;\npolicy.allowNonBitwiseGemm=true;\npolicy.preferredDevice=''%s'';\n',id); fclose(f);
cfg=nf_resources('ConfigDir',folder);
x=single(sin((1:64)'*.317)); X=reshape(single(sin((1:32*48)'*.319)),32,48);
ops=cfg.liveInventory.providers(strcmp(id,{cfg.liveInventory.providers.id})).executionOps;
cases={};
if all(ismember({'fft','ifft'},ops))
    cases={{'fft',x},{'ifft',x},{'fft2',X},{'ifft2',X},{'conv',x,x(1:7),'same'}};
    if any(matches & strcmp('hilbert',{rows.operation})), cases{end+1}={'hilbert',x}; end
end
G=single(eye(32))+single(sin((1:32)'*.21)*sin((1:32)*.21))/32;
if any(strcmp('cgemm',ops))
    v=complex(G,flipud(G)); cases=[cases,{{'mtimes',v,v},{'mtimes',G,v},{'mtimes',v,G}}];
end
if any(strcmp('chol',ops)), cases{end+1}={'chol',G,'lower'}; cases{end+1}={'chol',G,'upper'}; end
if any(strcmp('svdvals',ops)), cases{end+1}={'svdvals',G(1:16,:)}; end
if any(strcmp('trsm',ops)), cases{end+1}={'trsm',G,X(:,1:8),'upper'}; end
assert(~isempty(cases),'Supply a provider with an implemented operation fixture.');
for i=1:numel(cases)
    ca=cases{i}; job=nf_compute('describe',ca{:}); job.requireBitwise=false;
    advisory=nf_resource_select(cfg,job,cfg.liveInventory); assert(strcmp(advisory.id,id),advisory.reason);
    ref=nf_compute_reference(ca{1},ca(2:end),false);
    [y,r]=nf_compute(ca{:}); assert(strcmp(r.id,id),r.reason);
    assert(isequal(size(y),size(ref)) && max(abs(y(:)-ref(:))) < 2e-4*max(1,max(abs(ref(:)))));
end
if any(strcmp(ops,'fft'))
    bad=x; bad(2)=NaN; [y,r]=nf_compute('fft',bad); assert(strcmp(r.id,'cpu') && isequaln(y,fft(bad)));
end
if any(strcmp(ops,'chol'))
    bad=G; bad(1,1)=-4; [ref,P]=chol(bad);
    [y,r,p2]=nf_compute('chol',bad); assert(strcmp(r.id,'cpu') && p2==P && isequal(y,ref));
end
fprintf('PASS %d calibrated public operation cases through %s.\n',numel(cases),id);
end

function check(op,args)
% Evaluate non-contiguous, padded, truncated, row/column and solver signatures.
job=nf_compute_job(op,args{:}); assert(~isempty(job));
y=nf_compute_execute(@vendor,'fixture',job,args,2^30);
ref=nf_compute_reference(op,args,false);
tol=4e-5*max(1,max(abs(ref(:)))); assert(isequal(size(y),size(ref)) && isa(y,class(ref)) && max(abs(y(:)-ref(:)))<tol);
end

function y=vendor(op,~,a,varargin)
% Emulate the gateway contract on the CPU for deterministic shape tests.
switch op
    case {'fft','ifft'}, y=feval(op,a,[],1);
    case 'cgemm', y=a*varargin{1};
    case 'svdvals', y=svd(a);
    case 'chol', y=chol(a,varargin{1});
    case 'trsm', y=nf_compute_reference('trsm',{a,varargin{1},varargin{2}},false);
end
end

function y=wrong_sign(~,~,a,varargin)
% A provider returning the opposite transform must fail the timing qualification.
y=ifft(a,[],1);
end

function put_back(c,record,settings)
% Restore the original measurements in an explicitly disposable test profile.
save(c.snapshotFile,'record','-v7');
f=fopen(c.settingsFile,'wt'); if f>=0, fprintf(f,'%s',settings); fclose(f); end
end
