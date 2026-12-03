function test_nf_compute_worker(worker,id,syntheticHeadroom)
% TEST_NF_COMPUTE_WORKER  Validate real CLI dispatch through the public API.
% test_nf_compute_worker(absoluteWorker,deviceID) uses a POSIX host adapter
% for reversible error injection. Supply a device with measured headroom and
% a stable identity. For a CPU OpenCL implementation with synthetic test ID
% and unknown headroom, explicitly pass true as the third argument to report
% a 256 MiB fixture budget. The numerical operations still run in the worker.
% This is an optional native integration test, separate from the CPU test.
if nargin==0
    worker=getenv('NF_TEST_COMPUTE_ENGINE'); id=getenv('NF_TEST_COMPUTE_DEVICE');
    if isempty(worker) || isempty(id) || ispc
        fprintf('SKIP external GPU integration: supply the POSIX worker path and device ID.\n');
        return
    end
end
if nargin<3, syntheticHeadroom=false; end
assert(~ispc && isfile(worker));
cache=tempname; mkdir(cache);
fields={'NF_RESOURCE_GPU_WORKER','NF_TEST_COMPUTE_ENGINE','NF_TEST_COMPUTE_FAIL','NF_TEST_COMPUTE_TRACE'};
old=cellfun(@getenv,fields,'UniformOutput',false);
cleanup=onCleanup(@() finish(cache,fields,old)); %#ok<NASGU>
proxy=fullfile(cache,'worker');
fid=fopen(proxy,'wt'); assert(fid>=0);
fprintf(fid,'#!/bin/sh\n');
if syntheticHeadroom
    fprintf(fid,['if [ "$1" = probe ]; then\n' ...
        '"$NF_TEST_COMPUTE_ENGINE" "$@" | sed ''s/"freeBytes":null/"freeBytes":268435456/g''\nexit $?\nfi\n']);
end
fprintf(fid,'if [ "$1" = execute ] && [ -n "$NF_TEST_COMPUTE_TRACE" ]; then echo "$4" >> "$NF_TEST_COMPUTE_TRACE"; fi\n');
fprintf(fid,['if [ "$1" = execute ] && [ "$NF_TEST_COMPUTE_FAIL" = 1 ]; then exit 7; fi\n' ...
    'exec "$NF_TEST_COMPUTE_ENGINE" "$@"\n']);
fclose(fid);
q=char(39);
assert(system(['chmod 700 ' q strrep(proxy,q,[q '"' q '"' q]) q])==0);
setenv(fields{1},proxy); setenv(fields{2},worker); setenv(fields{3},''); setenv(fields{4},'');
cfg=nf_resources('ConfigDir',cache);
rows=cfg.calibration.dispatch;
mine=rows(strcmp({rows.id},id));
assert(~isempty(mine) && all([mine.correct]) && all([mine.seconds]>0));
fid=fopen(cfg.settingsFile,'at'); fprintf(fid,'\npolicy.preferredDevice=''%s'';\n',strrep(id,'''','''''')); fclose(fid);
nf_resources('ConfigDir',cache);
for precision={'single','double'}
    kind=precision{1}; a=reshape(cast(1:120,kind),[2 3 4 5]);
    if strcmp(kind,'single'), words=uint32(hex2dec({'80000000';'7fc00029';'00000001'}));
    else, words=bitor(bitshift(uint64(hex2dec({'80000000';'7ff80000';'00000000'})),32),uint64([0;41;1])); end
    a(1:3)=typecast(words,kind);
    for cx=0:1
        if cx, a=complex(a,circshift(a,2,2)); end
        order=[4 2 1 3]; [out,r]=nf_compute('permute',a,order); expected=permute(a,order);
        assert(strcmp(r.id,id) && same_bytes(out,expected),r.reason);
        [out,r]=nf_compute('ipermute',out,order); assert(strcmp(r.id,id) && same_bytes(out,a));
    end
end
% Run a public scientific routine in both arithmetic modes. Resampling
% dispatches its axis permutations independently of its interpolation method.
root=fileparts(fileparts(mfilename('fullpath'))); previousPath=path;
restore=onCleanup(@() path(previousPath)); %#ok<NASGU>
addpath(fullfile(root,'setutilities'),fullfile(root,'setutilities','hnf_setutilities'), ...
    fullfile(root,'helpers'),fullfile(root,'helpers','robustarithmetic'));
tf=struct('nsensor',2,'freqs',1:3,'times',1:4,'Fs',1,'power',reshape(1:48,[2 3 4 2]));
for mode={'robust','standard'}
    trace=fullfile(cache,[mode{1} '.log']); setenv(fields{4},trace);
    referenceGuard=nf_compute('cpuScope');
    expected=nf_resample(tf,[],1:.5:3,false,'arithmetic',mode{1});
    clear referenceGuard
    assert(~isfile(trace));
    actual=nf_resample(tf,[],1:.5:3,false,'arithmetic',mode{1});
    assert(isequaln(actual,expected) && isfile(trace) && ~isempty(strfind(fileread(trace),'permute')));
    setenv(fields{4},'');
end
a=reshape(single(1:24),[4 6]); b=reshape(single(1:18),[6 3]); expected=a*b;
[out,r]=nf_compute('mtimes',a,b); assert(strcmp(r.backend,'cpu') && isequal(out,expected));
fid=fopen(cfg.settingsFile,'at'); fprintf(fid,'policy.allowNonBitwiseGemm=true;\n'); fclose(fid);
nf_resources('ConfigDir',cache);
[out,r]=nf_compute('mtimes',a,b); assert(strcmp(r.id,id) && isequal(out,expected));
a(1)=NaN; [out,r]=nf_compute('mtimes',a,b); assert(strcmp(r.backend,'cpu') && isequaln(out,a*b));
a(1)=1;
setenv(fields{3},'1'); plan=nf_compute('plan','permute',a,[2 1]); assert(strcmp(plan.id,id));
[out,r]=nf_compute('permute',a,[2 1]);
assert(strcmp(r.backend,'cpu') && ~isempty(strfind(r.reason,'CPU retry')) && isequal(out,a.'));
setenv(fields{3},'');
guard=nf_compute('cpuScope'); [~,r]=nf_compute('permute',a,[2 1]); assert(strcmp(r.backend,'cpu')); clear guard

% Force timing ordering solely to exercise automatic selection at a measured
% size. Artificial speed here is independent from the measured performance.
data=load(cfg.snapshotFile,'record'); original=data.record; record=original;
[record.calibration.dispatch.cpuSeconds]=deal(20); [record.calibration.dispatch.seconds]=deal(1);
save(cfg.snapshotFile,'record','-v7');
fid=fopen(cfg.settingsFile,'a'); fprintf(fid,'policy.preferredDevice='''';\n'); fclose(fid);
nf_resources('ConfigDir',cache);
a=reshape(single(1:(32*64*8)),[32 64 8]);
[out,r]=nf_compute('permute',a,[2 1 3]); assert(strcmp(r.id,id) && isequal(out,permute(a,[2 1 3])));
% No extrapolation and no stale CPU, binary or GPU timing after identity changes.
[~,r]=nf_compute('permute',a(1:2,1:2,1),[2 1]); assert(strcmp(r.backend,'cpu'));
bad=record; bad.calibration.workerKey='old binary'; replace_snapshot(cfg,cache,bad);
[~,r]=nf_compute('permute',a,[2 1 3]); assert(strcmp(r.backend,'cpu'));
bad=record; idx=strcmp({bad.inventory.gpus.id},id); bad.inventory.gpus(idx).driver='old driver'; replace_snapshot(cfg,cache,bad);
[~,r]=nf_compute('permute',a,[2 1 3]); assert(strcmp(r.backend,'cpu'));
bad=record; bad.inventory.cpu.model='foreign CPU'; replace_snapshot(cfg,cache,bad);
[~,r]=nf_compute('permute',a,[2 1 3]); assert(strcmp(r.backend,'cpu'));
replace_snapshot(cfg,cache,record);
fid=fopen(cfg.settingsFile,'a'); fprintf(fid,'policy.memoryFraction=1e-12;\n'); fclose(fid);
nf_resources('ConfigDir',cache);
[~,r]=nf_compute('permute',a,[2 1 3]); assert(strcmp(r.backend,'cpu'));
fid=fopen(cfg.settingsFile,'a'); fprintf(fid,'policy.memoryFraction=.8; policy.useAccelerators=false;\n'); fclose(fid);
nf_resources('ConfigDir',cache);
assert(~nf_compute('enabled'));
[out,r]=nf_compute('permute',a,[2 1 3]); assert(strcmp(r.backend,'cpu') && isequal(out,permute(a,[2 1 3])));
end

function valid=same_bytes(a,b)
% Verify scalar class, shape, complexity and bytes of both components.
valid=strcmp(class(a),class(b)) && isequal(size(a),size(b)) && isreal(a)==isreal(b) && ...
    isequal(typecast(real(a(:)),'uint8'),typecast(real(b(:)),'uint8')) && ...
    isequal(typecast(imag(a(:)),'uint8'),typecast(imag(b(:)),'uint8'));
end

function replace_snapshot(cfg,cache,record)
% Isolate policy tests from calibration work by refreshing the same fixture.
save(cfg.snapshotFile,'record','-v7'); nf_resources('ConfigDir',cache);
end

function finish(cache,fields,old)
% Restore test-only worker options and remove user-data-free staging files.
clear nf_resources
for i=1:numel(fields), setenv(fields{i},old{i}); end
if isfolder(cache), rmdir(cache,'s'); end
end
