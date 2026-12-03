function test_nf_deploy_native()
% Build a real NF MEX, reuse it without a compiler, and repair a deleted,
% damaged or wrong-ABI binary in an isolated user profile. The release tree
% and the original NF startup configuration are untouched.
%
% Exercise compile-cache reuse, fallback and release-input rejection using a temporary
% profile and real kernel.
base=fileparts(fileparts(mfilename('fullpath')));
previous=path; guard=onCleanup(@() path(previous)); %#ok<NASGU>
addpath(fullfile(base,'private'),'-begin');
if ~usejava('jvm'), fprintf('Native repair fixture requires JVM-enabled interpreter.\n'); return; end
work=tempname; mkdir(work); cleanup=onCleanup(@() remove_work(work)); %#ok<NASGU>
root=fullfile(work,'tree'); profile=fullfile(work,'profile'); mkdir(root);
folder=fullfile('phaseamplitudecoupling','hnf_phaseamplitudecoupling');
src=fullfile(folder,'hnf_compsum_mex.c');
mkdir(fullfile(root,folder));
if ~isfile(fullfile(base,src))
    error('NeuroFreq:TestRelease','Use an NF review checkout containing the NF MEX sources.');
end
copyfile(fullfile(base,src),fullfile(root,src));
off=struct('mode','off');
[r,d,a]=nf_deploy_native(root,profile,off);
assert(r.total==1 && r.ready==0 && strcmp(r.targets.status,'off') && isempty(d) && isempty(fieldnames(a)) && ~isfolder(profile));
[r,d,a]=nf_deploy_native(root,profile);
assert(r.ready==1 && isequal(r.attempted,{'hnf_compsum_mex'}) && strcmp(r.targets.status,'built'),r.targets.detail);
assert(~isfolder(fullfile(root,'dependencies')) && numel(d)==1 && nf_under(a.hnf_compsum_mex,profile));
addpath(d{1},'-begin'); assert(hnf_compsum_mex([1;2;3],1)==6); clear hnf_compsum_mex; rmpath(d{1});
[warm,~,~]=nf_deploy_native(root,profile);
assert(warm.ready==1 && isempty(warm.attempted) && strcmp(warm.targets.status,'verified'));
delete(a.hnf_compsum_mex);
[fixed,~,a]=nf_deploy_native(root,profile);
assert(fixed.ready==1 && strcmp(fixed.targets.status,'built') && isfile(a.hnf_compsum_mex));
% Simulate both a corrupted binary and a modified neighboring checksum. The
% independently saved first-build hash must still force a fresh generation.
bad=a.hnf_compsum_mex;
write_text(bad,'corrupt'); write_text(fullfile(fileparts(bad),'sha256.txt'),nf_native_digest({bad},'NF binary v1'));
[fixed,~,a]=nf_deploy_native(root,profile);
assert(fixed.ready==1 && strcmp(fixed.targets.status,'built') && ~strcmp(a.hnf_compsum_mex,bad));
[b,~,a]=nf_deploy_native(root,profile,[],{src});
assert(b.ready==0 && strcmp(b.targets.status,'blocked') && isempty(b.attempted) && isempty(fieldnames(a)));
header=fullfile(folder,'fixture.h');
write_text(fullfile(root,header),'/* fixture */');
b=nf_deploy_native(root,profile,[],{header});
assert(b.ready==0 && strcmp(b.targets.status,'blocked') && isempty(b.attempted));
delete(fullfile(root,header));
% An ABI-mismatched persisted installation receipt cannot activate this binary.
[legacy,~]=nf_native_build(root,'auto');
badABI=legacy; badABI.abi='wrong ABI';
[r,~,a]=nf_deploy_native(root,fullfile(work,'new-profile'),badABI);
assert(r.ready==1 && strcmp(r.targets.status,'built') && nf_under(a.hnf_compsum_mex,fullfile(work,'new-profile')));
[r,~,a]=nf_deploy_native(root,fullfile(work,'reuse-legacy'),legacy);
assert(r.ready==1 && isempty(r.attempted) && nf_under(a.hnf_compsum_mex,fullfile(root,'dependencies')));
% A failure persists across initializations. A source or toolchain environment
% change, or explicit retry, permits another attempt before the one-hour expiry.
write_text(fullfile(root,src),'#error intentional fixture failure');
[r,~,a]=nf_deploy_native(root,profile);
assert(r.ready==0 && strcmp(r.targets.status,'fallback') && ~isempty(r.attempted) && isempty(fieldnames(a)));
r=nf_deploy_native(root,profile); assert(r.ready==0 && isempty(r.attempted));
r=nf_deploy_native(root,profile,[],{},true); assert(r.ready==0 && ~isempty(r.attempted));
copyfile(fullfile(base,src),fullfile(root,src),'f');
[r,d,a]=nf_deploy_native(root,profile); assert(r.ready==1 && ~isempty(r.attempted));
assert(~strcmp(a.hnf_compsum_mex,bad));
addpath(d{1},'-begin'); assert(hnf_compsum_mex([1;2;3],1)==6); clear hnf_compsum_mex; rmpath(d{1});
% Simulate a healthy release plus a warmed session with a cached empty
% drift list. Same-size/mtime local source edits must not become binary code.
releaseProfile=fullfile(work,'release-profile');
sourceFile=fullfile(root,src); headerFile=fullfile(root,header);
write_text(headerFile,'/* clean release header */');
releasePaths=sort({strrep(src,filesep,'/'),strrep(header,filesep,'/')});
lines={'# NeuroFreq SHA-256 file manifest v1'};
for k=1:numel(releasePaths)
    h=nf_release_sha256(fullfile(root,releasePaths{k}));
    lines{end+1}=sprintf('%s\t%s',h,releasePaths{k}); %#ok<AGROW>
end
lines{end+1}=sprintf('# END\t2');
write_text(fullfile(root,'nf_release_manifest.tsv'),sprintf('%s\n',lines{:}));
r=nf_deploy_native(root,releaseProfile,[],{},false,true);
assert(r.ready==1 && strcmp(r.targets.status,'built'),r.targets.detail);
original=fileread(sourceFile);
edited=original;
comment=strfind(edited,'/*'); assert(~isempty(comment));
edited(comment(1)+2)='X';
jfile=javaObject('java.io.File',sourceFile); stamp=jfile.lastModified();
write_text(sourceFile,edited); assert(jfile.setLastModified(stamp));
r=nf_deploy_native(root,releaseProfile,[],{},false,true);
assert(r.ready==0 && strcmp(r.targets.status,'blocked') && ~isempty(strfind(r.targets.detail,'modified')) && isempty(r.attempted));
write_text(sourceFile,original); assert(jfile.setLastModified(stamp));
intruder=fullfile(root,folder,'unknown.h'); write_text(intruder,'/* new */');
r=nf_deploy_native(root,releaseProfile,[],{},false,true);
assert(r.ready==0 && strcmp(r.targets.status,'blocked') && ~isempty(strfind(r.targets.detail,'unexpected')) && isempty(r.attempted));
delete(intruder); delete(headerFile);
r=nf_deploy_native(root,releaseProfile,[],{},false,true);
assert(r.ready==0 && strcmp(r.targets.status,'blocked') && ~isempty(strfind(r.targets.detail,'missing')));
end

function write_text(file,value)
% Stage test source or state with explicit byte-preserving file I/O.
fid=fopen(file,'wb'); assert(fid>=0);
guard=onCleanup(@() fclose(fid)); %#ok<NASGU>
assert(fwrite(fid,uint8(value),'uint8')==numel(value));
end

function remove_work(work)
% Unload the fixture MEX before deleting its temporary build directory, where a loaded
% binary can hold an open file handle.
clear hnf_compsum_mex;
if isfolder(work), rmdir(work,'s'); end
end
