function test_nf_resource_wait()
% TEST_NF_RESOURCE_WAIT  Exercise active, completed, and abandoned profile locks.
% Uses sub-second idle thresholds and a local POSIX writer to simulate a
% multi-device calibration longer than the waiter's idle timeout.
root=fileparts(fileparts(mfilename('fullpath'))); prior=path;
restore=onCleanup(@() path(prior)); %#ok<NASGU>
addpath(fullfile(root,'private'));
folder=tempname; mkdir(folder);
clean=onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
target=fullfile(folder,'done'); lock=fullfile(folder,'first-use.lock');
[guard,pulse]=nf_resource_first_use(folder,{target},.4);
pulse(); pulse(); m=dir(fullfile(lock,'*.pulse')); assert(isscalar(m) && m.bytes==2);
clear guard; assert(~isfolder(lock));

% A foreign claim remains in place even after prolonged inactivity.
mkdir(lock); marker=fullfile(lock,'foreign.pulse');
fid=fopen(marker,'w'); fclose(fid); observed='';
try, nf_resource_first_use(folder,{target},.25); catch problem, observed=problem.identifier; end
assert(strcmp(observed,'NeuroFreq:ResourceBusy') && isfile(marker));
if ispc, return; end
script=fullfile(folder,'writer.sh');
fid=fopen(script,'w'); assert(fid>=0);
fprintf(fid,['#!/bin/sh\nfor tick in 1 2 3 4 5 6 7 8; do\n' ...
    'sleep .15; printf x >> "$1"; done\nprintf done > "$2"\n']); fclose(fid);
args={script,marker,target}; q=char(39);
for i=1:numel(args), args{i}=[q strrep(args{i},q,[q '"' q '"' q]) q]; end
assert(system(['/bin/sh ' strjoin(args,' ') ' >/dev/null 2>&1 &'])==0);
started=tic; guard=nf_resource_first_use(folder,{target},.65);
assert(toc(started)>.65 && isempty(guard) && isfile(target) && isfile(marker));
end
