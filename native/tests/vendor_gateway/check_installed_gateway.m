function check_installed_gateway(root)
% CHECK_INSTALLED_GATEWAY  Exercise offline first installation in a disposable NF copy.
% Pass the absolute path to a writable release export with a current manifest.
% Provide a configured native C++ compiler. The test sets temporary user
% profile and sandbox variables and allows nf_install to write its normal
% local dependency receipts in that export. No GPU hardware is required.
original=path;
names={'NF_RESOURCE_CONFIG_HOME','NF_SANDBOX_HOME'};
previous=cellfun(@getenv,names,'UniformOutput',false);
work=tempname; mkdir(work);
restore=onCleanup(@() cleanup(original,names,previous,work)); %#ok<NASGU>
setenv(names{1},fullfile(work,'profiles'));setenv(names{2},fullfile(work,'sandbox'));
addpath(root,fullfile(root,'private'),'-begin');
install=nf_install('Repository','local','Dependencies','existing','SavePath',false);
s=install.initialization;
% Installation deliberately exposes only NF's root. Add the private directory
% in this test process to inspect the captured ABI, then restore on return.
addpath(fullfile(root,'private'),'-begin');
assert(s.ready && isfield(s.nativePolicy,'hnf_vendor_gpu_mex'));
assert(strcmp(s.resources.vendorGatewayStatus,'Verified in-process vendor MEX gateway available.'));
% An Octave function reached by adding private/ explicitly can have a
% separate persistent instance from that reached via the owning NF function.
[gateway,key,msg]=nf_vendor_gateway('prepare',root,s.resources.directory,[]);
assert(~isempty(gateway),'Verified fixture gateway missing: %s',msg);
assert(strcmp(gateway('abi'),'nf-vendor-gemm-v1') && ~isempty(key));
for k=1:5
    rows=gateway('probe'); assert(isstruct(rows) && isfield(rows,'library'));
    assert(nf_run(@() mtimes([1 2],[3;4]))==11);
end
[denied,~,detail]=nf_vendor_gateway('prepare',root,s.resources.directory,struct('mode','off'));
assert(isempty(denied) && ~isempty(detail));
assert(isempty(nf_vendor_gateway('current')));
fprintf('PASS installed MEX ABI, verified generation, repeated start/probe and native-off.\n');
end

function cleanup(original,names,previous,work)
% Release the test function handle and cached native selection before restoring
% the environment. The caller owns the disposable export and its local receipts.
nf_vendor_gateway('clear');
path(original);
for k=1:numel(names), setenv(names{k},previous{k}); end
if isfolder(work), rmdir(work,'s'); end
end
