function test_nf_resource_gpus()
% TEST_NF_RESOURCE_GPUS  Separate physical scheduler records from vendor math endpoints.
% Drivers on one board can expose both native and OpenCL BLAS. Check their
% independent fingerprints, one physical GPU, live memory enrichment and
% conflict handling with synthetic records that never allocate a GPU.
root=fileparts(fileparts(mfilename('fullpath')));
oldPath=path; restorePath=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(root,fullfile(root,'private'));
test_display_metadata();
test_mac_registry();
blank=nf_resource_gpu_record(); os=blank; os.id='pci-0000:03:00.0';
os.name='Tesla P4'; os.pciBusId='0000:03:00.0'; os.uuid='GPU-12345678-1234-1234-1234-123456789abc';
os.vendor='NVIDIA'; os.backend='management'; os.computeCapability='6.1';
os.totalBytes=8*2^30; os.freeBytes=4*2^30;
one=blank; one.id='cublas:demo'; one.name='Tesla P4'; one.vendor='NVIDIA'; one.backend='cublas';
one.library='fixture/1'; one.driver='CUDA driver'; one.uuid=os.uuid; one.computeUnits=20;
one.usable=true; one.executionOps={'gemm'}; one.fp64Known=true; one.fp64=true;
two=one; two.id='clblast:demo'; two.backend='clblast'; two.library='fixture/2'; two.driver='ICD driver';
two.pciBusId=os.pciBusId; two.uuid='';
[boards,ep,complete]=nf_resource_gpu_inventory([one two],os,true,{});
assert(complete && isscalar(boards) && boards.usable && boards.coresFP32==2560 && boards.coresFP64==80);
assert(boards.fp64Known && boards.fp64 && numel(ep)==2 && all(strcmp({ep.physicalId},os.id)));
assert(isequal({ep.library},{'fixture/1','fixture/2'}) && isequal({ep.driver},{'CUDA driver','ICD driver'}));
assert(all([ep.freeBytes]==os.freeBytes));
[b,e]=nf_resource_gpu_inventory([one two],os,true,{one.id}); assert(b.usable && isequal([e.usable],[false true]));
[b,e]=nf_resource_gpu_inventory([one two],os,true,{os.id}); assert(~b.usable && ~any([e.usable]));
[~,e,c]=nf_resource_gpu_inventory([one one],os,true,{}); assert(~c && isempty(e));
bad=two; bad.uuid='GPU-11111111-1111-1111-1111-111111111111';
[b,e,c]=nf_resource_gpu_inventory(bad,os,true,{}); assert(~c && ~b.usable && isempty(e.physicalId) && isnan(e.freeBytes));
% A management row sometimes has only a PCI slot. If the complete provider
% set shows two logical UUIDs on that bus, neither logical endpoint can
% borrow its physical board's free memory, regardless of probe order.
partition=one; partition.pciBusId=os.pciBusId;
osNoUuid=os; osNoUuid.uuid='';
[b,e,c]=nf_resource_gpu_inventory([partition bad],osNoUuid,true,{});
assert(~c && isscalar(b) && ~b.usable && all(cellfun(@isempty,{e.physicalId})) && all(isnan([e.freeBytes])));
[~,e]=nf_resource_gpu_inventory([partition bad],osNoUuid,true,{osNoUuid.id});
assert(~any([e.usable]));
differentMaker=partition; differentMaker.id='other'; differentMaker.vendor='Advanced Micro Devices, Inc.';
differentMaker.uuid=''; differentMaker.rocrUuid='GPU-1111111111111111';
[b,e,c]=nf_resource_gpu_inventory([partition differentMaker],osNoUuid,true,{});
assert(~c && ~b.usable && all(cellfun(@isempty,{e.physicalId})));
moved=partition; moved.id='moved'; moved.pciBusId='0001:03:00.0';
[~,e,c]=nf_resource_gpu_inventory([moved partition],osNoUuid,true,{});
assert(~c && all(cellfun(@isempty,{e.physicalId})));
[b,e,c]=nf_resource_gpu_inventory([one two],blank([]),false,{});
assert(~c && numel(e)==2 && isscalar(b) && isempty(e(2).physicalId));
% With no authorized runtime provider and an allocation mask, do not inspect
% OS devices outside the allocation. A stub management command records any call.
if ispc, return; end
folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
keys={'SLURM_JOB_ID','CUDA_VISIBLE_DEVICES','PATH','RUSTICL_ENABLE','RUSTICL_DEVICE_TYPE'};
old=cellfun(@getenv,keys,'UniformOutput',false); restore=onCleanup(@() restore_environment(keys,old)); %#ok<NASGU>
setenv('SLURM_JOB_ID','1'); setenv('CUDA_VISIBLE_DEVICES','0'); setenv('PATH',[folder pathsep old{3}]);
write_exe(fullfile(folder,'nvidia-smi'),['touch "' folder '/management-called"']);
[d,m,notes,c,key,limited,e]=nf_resource_gpus('probe',struct('useAccelerators',false));
assert(limited && isempty(d) && isempty(m) && isempty(e) && isempty(key) && ~c && ~isempty(notes));
assert(~isfile(fullfile(folder,'management-called')));
% Test bare driver enablement against the caller's remaining allocation
% constraints. On a scheduled test node those constraints still apply.
restore_environment(keys(1:2),old(1:2));
% Preserve a caller's Rusticl allocation, including an explicitly empty
% mask. The unrestricted variations are only valid on an unmasked host.
if system('/bin/sh -c ''test -z "${RUSTICL_ENABLE+x}${RUSTICL_DEVICE_TYPE+x}"''')~=0, return; end
[~,~,~,~,~,base]=nf_resource_gpus('probe',struct('useAccelerators',false));
for v={'iris','iris,radeonsi','future_driver2'}
    setenv('RUSTICL_ENABLE',v{1});
    [~,~,~,~,~,limited]=nf_resource_gpus('probe',struct('useAccelerators',false)); assert(limited==base);
end
for v={'iris:1','iris,radeonsi:1','iris,','iris,,foo',sprintf('iris\n')}
    setenv('RUSTICL_ENABLE',v{1});
    [~,~,~,~,~,limited]=nf_resource_gpus('probe',struct('useAccelerators',false)); assert(limited);
end
setenv('RUSTICL_ENABLE','iris'); setenv('RUSTICL_DEVICE_TYPE','gpu');
[~,~,~,~,~,limited]=nf_resource_gpus('probe',struct('useAccelerators',false)); assert(limited);
end

function write_exe(path,body)
% Stage an executable shell fixture and set its mode before calling it as a synthetic
% resource probe.
f=fopen(path,'wt'); assert(f>=0); fprintf(f,'#!/bin/sh\n%s\n',body); fclose(f);
[s,~]=nf_resource_command({'chmod','700',path},3,1024); assert(s==0);
end

function restore_environment(k,v)
% Reinstate saved GPU visibility and test PATH variables, including
% previously unset entries.
for i=1:numel(k)
    if isempty(v{i}) && exist('unsetenv','builtin'), unsetenv(k{i}); else, setenv(k{i},v{i}); end
end
end

function test_display_metadata()
% Check the normalized GPU fields recovered from synthetic platform display
% inventories against the expected model and device capabilities.
source=nf_resource_gpu_record(); source.id='clblast-unlinked'; source.name='Apple M2 Max';
source.vendor='Apple'; source.usable=true; source.backend='clblast'; source.driver='OpenCL driver';
for value={38,'38'}
    info=struct('sppci_model','Apple M2 Max','sppci_cores',value{1},'spdisplays_vram','64 GB');
    os=nf_resource_display_info('macos',jsonencode(struct('SPDisplaysDataType',info)));
    assert(os.appleGPUCores==38 && strcmp(os.architecture,'Apple M2 Max') && strcmp(os.memoryDomain,'shared') && isnan(os.totalBytes));
    os.freeBytes=100; os.pciBusId='0000:01:00.0'; os.slurmType='example'; os.maxAllocationBytes=90;
    d=nf_resource_describe_gpus(source,os);
    assert(d.appleGPUCores==38 && strcmp(d.memoryDomain,'shared') && strcmp(d.architecture,'Apple M2 Max'));
    assert(strcmp(d.id,'clblast-unlinked') && isempty(d.pciBusId) && isnan(d.freeBytes) && isnan(d.maxAllocationBytes) && isempty(d.slurmType));
    assert(~isempty(d.descriptionSource) && isnan(d.coresFP32) && strcmp(d.driver,'OpenCL driver'));
    d=nf_resource_describe_gpus(source,[os os]); assert(isnan(d.appleGPUCores));
    d=nf_resource_describe_gpus([source source],os); assert(all(isnan([d.appleGPUCores])));
    src=source; src.pciBusId='0000:02:00.0'; d=nf_resource_describe_gpus(src,os); assert(isnan(d.appleGPUCores));
end
info=struct('Name','Intel(R) UHD Graphics 630','AdapterCompatibility','Intel Corporation', ...
    'VideoProcessor','Intel(R) UHD Graphics Family','DriverVersion','12.345','PNPDeviceID','PCI\VEN_8086');
os=nf_resource_display_info('windows',jsonencode(info));
source.name='Intel UHD Graphics 630'; source.vendor='Intel(R) Corporation';
d=nf_resource_describe_gpus(source,os); assert(strcmp(d.managementDriver,'12.345') && strcmp(d.processorName,info.VideoProcessor));
assert(strcmp(d.driver,'OpenCL driver') && isempty(d.uuid) && isempty(d.pciBusId) && isnan(d.freeBytes));
source.vendor='AMD'; d=nf_resource_describe_gpus(source,os); assert(isempty(d.managementDriver));
end

function test_mac_registry()
% Metal and Apple OpenCL endpoints with a common IOKit identifier describe
% one board. Distinct 64-bit IDs on like-model cards must remain distinct.
g=nf_resource_gpu_record(); g.idSource='registry-id'; g.vendor='Apple';
g.usable=true; g.library='test'; g.id='mps-registry-fedcba9876543210';
g.backend='mps'; g.executionOps={'gemm'};
cl=g; cl.backend='clfft'; cl.id='clfft-registry-fedcba9876543210'; cl.executionOps={'fft','ifft'};
other=cl; other.id='clfft-registry-fedcba9876543211';
[boards,providers]=nf_resource_gpu_inventory([g cl other],g([]),false,{});
assert(numel(boards)==2 && numel(providers)==3);
assert(strcmp(providers(1).physicalId,providers(2).physicalId));
assert(~strcmp(providers(2).physicalId,providers(3).physicalId));
end
