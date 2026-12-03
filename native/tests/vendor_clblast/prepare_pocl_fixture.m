function prepare_pocl_fixture(source,work)
% PREPARE_POCL_FIXTURE  Enable the PoCL CPU test backend in a disposable checkout.
% source identifies the NF checkout. work is an empty writable test directory.
% Build a release manifest for the copied files, including the explicit test
% identity/memory substitution. NF then builds an ordinarily authorized MEX.
root=fullfile(work,'nf');
assert(isfolder(work) && ~isfolder(root),'Use a fresh test directory.');
addpath(source,fullfile(source,'tools'));
files=nf_verify_release('inventory',source);
assert(isempty(files.errors) && isempty(files.unsafe));
mkdir(root);
for k=1:numel(files.paths)
    key=files.paths{k};
    target=fullfile(root,key); parent=fileparts(target);
    if ~isfolder(parent), mkdir(parent); end
    [ok,msg]=copyfile(fullfile(source,key),target); assert(ok,msg);
end
file=fullfile(root,'native','vendor','nf_clblast.cpp');
original=fileread(file);
fid=fopen(file,'wb'); assert(fid>=0);
closeFile=onCleanup(@() fclose(fid));
bytes=unicode2native(['#define NF_CLBLAST_TEST_POCL_CPU 1' char(10) original],'UTF-8');
assert(fwrite(fid,bytes,'uint8')==numel(bytes));
clear closeFile
nf_make_release_manifest(root);
end
