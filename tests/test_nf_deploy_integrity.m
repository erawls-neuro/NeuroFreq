function test_nf_deploy_integrity()
% Use a clean disposable distribution with same-size edits, binary data,
% linked content, missing files, deliberate local copies and an invalid manifest.
%
% Check the complete integrity report when baseline content differs and when the
% manifest itself is missing or damaged.
api=fileparts(fileparts(mfilename('fullpath')));
original=path; guard=onCleanup(@() path(original)); %#ok<NASGU>
addpath(api,fullfile(api,'tools'),fullfile(api,'private'));
[watch,block]=nf_deploy_entry('native/vendor/nf_clblast.cpp'); assert(watch && ~block);
[watch,block]=nf_deploy_entry('native/vendor/unknown.m'); assert(watch && block);
folder=tempname; mkdir(folder); clean=onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
mkdir(fullfile(folder,'core')); mkdir(fullfile(folder,'dependencies')); mkdir(fullfile(folder,'sandbox'));
write(fullfile(folder,'core','nf_demo.m'),uint8('1234'));
write(fullfile(folder,'core','data.bin'),uint8([0 255 45]));
write(fullfile(folder,'dependencies','readme_dependencies.txt'),uint8('release'));
write(fullfile(folder,'sandbox','README.md'),uint8('release'));
m=nf_make_release_manifest(folder); a=fileread(m);
r=nf_verify_release(folder); assert(r.ok && r.checkedCount==4 && r.verified);
assert(nf_deploy_runtime_matches(folder,r.manifestDigest));
tmp=fullfile(folder,'core','foreign.m'); write(tmp,uint8('test'));
assert(~nf_deploy_runtime_matches(folder,r.manifestDigest)); delete(tmp);
pkg=fullfile(folder,'core','+foreign'); mkdir(pkg);
assert(~nf_deploy_runtime_matches(folder,r.manifestDigest)); rmdir(pkg);
assert(nf_deploy_runtime_matches(folder,r.manifestDigest));
source=fullfile(folder,'core','nf_demo.m');
if usejava('jvm')
    stampFile=javaObject('java.io.File',source); originalStamp=stampFile.lastModified();
end
write(source,uint8('4321'));
if usejava('jvm'), assert(stampFile.setLastModified(originalStamp)); end
assert(~nf_deploy_runtime_matches(folder,r.manifestDigest));
delete(fullfile(folder,'core','data.bin')); write(fullfile(folder,'core','extra.m'),uint8('x'));
mkdir(fullfile(folder,'dependencies','_nf_local')); mkdir(fullfile(folder,'addons','plugin'));
write(fullfile(folder,'sandbox','myscript.m'),uint8('x'));
r=nf_verify_release(folder);
assert(~r.ok && r.verified && isequal(r.modified,{'core/nf_demo.m'}) && ...
    isequal(r.missing,{'core/data.bin'}) && isequal(r.added,{'core/extra.m'}));
assert(isequal(r.addons.localAddonDirectories,{'plugin'}));
% Two vendors have the same entry point. Only the selected one may satisfy
% this addon; required files must be present in its own source tree.
provider=fullfile(folder,'dependencies','vendor');
entries=fullfile(provider,'TFCE','Dependencies');
other=fullfile(folder,'dependencies','unselected'); mkdir(other); mkdir(entries);
write(fullfile(entries,'ept_ChN2.m'),uint8('function ept_ChN2; end'));
write(fullfile(other,'ept_ChN2.m'),uint8('function ept_ChN2; end'));
for file={'ept_mex_TFCE2D.c','ept_mex_TFCE3D.c'}, write(fullfile(entries,file{1}),uint8('src')); end
addon=struct('key','ept_tfce','root',provider,'paths',{{entries}},'available',true,'status','available');
config=struct('eeglabRoot','','scopePaths',{{entries,other}},'addons',addon);
configPath=nf_runtime_file(folder,true); save(configPath,'config');
r=nf_verify_release(folder); assert(r.addons.catalog(1).available);
config.scopePaths={other,entries}; save(configPath,'config');
r=nf_verify_release(folder); assert(~r.addons.catalog(1).available);
delete(fullfile(entries,'ept_mex_TFCE2D.c'));
config.scopePaths={entries,other}; save(configPath,'config');
r=nf_verify_release(folder); assert(~r.addons.catalog(1).available && ...
    isequal(r.addons.catalog(1).missingFiles,{'TFCE/Dependencies/ept_mex_TFCE2D.c'}));
if exist('OCTAVE_VERSION','builtin') && ~ispc
    [err,msg]=symlink(folder,fullfile(folder,'core','cycle')); assert(err==0,msg);
    [err,msg]=symlink(fullfile(folder,'gone'),fullfile(folder,'core','dangling')); assert(err==0,msg);
    r=nf_verify_release(folder); assert(numel(r.unsafe)==2);
end
write(m,uint8(strrep(a,'core/nf_demo.m','../escape')));
r=nf_verify_release(folder); assert(~r.ok && ~r.verified && ~isempty(r.problem));
delete(m); r=nf_verify_release(folder);
assert(~r.verified && ~isfile(m));
end

function write(file,data)
% Write the fixture as raw bytes so hash checks include binary content and exact line
% endings.
fid=fopen(file,'wb'); assert(fid>=0); done=onCleanup(@() fclose(fid)); %#ok<NASGU>
fwrite(fid,data,'uint8');
end
