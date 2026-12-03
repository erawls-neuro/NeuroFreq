function test_nf_compute()
% TEST_NF_COMPUTE  Check CPU reference semantics and scoped public policy.
% Use an isolated profile to exercise migration of legacy settings and a
% legacy snapshot, including explicit CPU-only recalibration.
cache=tempname;
mkdir(cache);
cleanup=onCleanup(@() finish(cache)); %#ok<NASGU>
clear nf_resources
assert(~nf_compute('enabled'));
a=reshape(single(1:24),[2 3 4]); order=[3 1 2]; expected=permute(a,order);
[out,r]=nf_compute('permute',a,order);
assert(isequal(out,expected) && strcmp(r.backend,'cpu') && isempty(nf_resources('active')));
cfg=nf_resources('ConfigDir',cache);
assert(nf_compute('enabled'));
scope=nf_compute('cpuScope'); assert(~nf_compute('enabled'));
inner=nf_compute('cpuScope'); clear scope; assert(~nf_compute('enabled'));
clear inner; assert(nf_compute('enabled'));
try
    scope_error();
catch problem
    assert(strcmp(problem.identifier,'NF:test:Scope'));
end
assert(nf_compute('enabled'));
assert(isequal(nf_compute('ipermute',expected,order),a));
assert(isequal(nf_compute('permute',uint16(a),order),uint16(expected)));
assert(isequal(nf_compute('permute',zeros(0,2,3),order),zeros(3,0,2)));
assert(isequal(nf_compute('mtimes',sparse([1 2]),[3;4]),11));
assert(isequal(nf_compute('mtimes',2,3*ones(2,3)),6*ones(2,3)));
reference_error=''; actual_error='';
try, permute(a,[1 1 2]); catch ex, reference_error=ex.message; end
try, nf_compute('permute',a,[1 1 2]); catch ex, actual_error=ex.message; end
assert(~isempty(reference_error) && strcmp(actual_error,reference_error));

% Edit a profile as a site might have done before any compute fields existed.
data=load(cfg.snapshotFile,'record'); record=data.record;
record.calibration=rmfield(record.calibration,'dispatch');
save(cfg.snapshotFile,'record','-v7');
fid=fopen(cfg.settingsFile,'w'); assert(fid>=0);
fprintf(fid,'policy=struct(''memoryFraction'',.43,''disabledDevices'',{{}},''worker'','''');\n');
fclose(fid);
cfg=nf_resources('ConfigDir',cache);
assert(cfg.policy.memoryFraction==.43 && cfg.policy.useAccelerators && ~cfg.policy.allowNonBitwiseGemm);
[~,r]=nf_compute('permute',a,order); assert(strcmp(r.backend,'cpu'));
fid=fopen(cfg.settingsFile,'a'); fprintf(fid,'policy.useAccelerators=false;\n'); fclose(fid);
nf_resources('ConfigDir',cache);
assert(~nf_compute('enabled'));
[out,r]=nf_compute('permute',a,order); assert(isequal(out,expected) && strcmp(r.backend,'cpu'));
settings=fileread(cfg.settingsFile); admin=sprintf('# administrator-selected scheduler text\n');
fid=fopen(cfg.slurmFile,'w'); fprintf(fid,'%s',admin); fclose(fid);
new=nf_resources('recalibrate');
assert(strcmp(new.directory,cache) && new.calibration.schemaVersion==2);
assert(strcmp(fileread(new.settingsFile),settings) && strcmp(fileread(new.slurmFile),admin));
assert(~new.policy.useAccelerators && ~isfield(new.policy,'worker'));
end

function scope_error()
% Unwinding must restore the active outer policy.
guard=nf_compute('cpuScope'); %#ok<NASGU>
error('NF:test:Scope','Intentional unwinding fixture.');
end

function finish(cache)
% Drop the isolated profile and restore the environment for subsequent suites.
clear nf_resources
if isfolder(cache), rmdir(cache,'s'); end
end
