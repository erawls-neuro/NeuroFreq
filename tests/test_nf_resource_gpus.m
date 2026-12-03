function test_nf_resource_gpus()
% Check adapter boundaries with a synthetic worker and NVIDIA management CLI.
% No installed accelerator is required. A fixture never probes real hardware.
%
% Verify CPU-process isolation, worker output handling and that management
% observations cannot turn an unverified adapter into usable compute.
priorPath=path; restorePath=onCleanup(@() path(priorPath)); %#ok<NASGU>
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'private'));
test_display_metadata();
if ispc, return, end
folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
keys={'SLURM_JOB_ID','CUDA_VISIBLE_DEVICES','PATH','ROCR_VISIBLE_DEVICES'}; old=cellfun(@getenv,keys,'UniformOutput',false);
restore=onCleanup(@() restore_environment(keys,old)); %#ok<NASGU>
uuid='12345678-1234-1234-1234-123456789abc'; id=['opencl-uuid-' strrep(uuid,'-','')];
setenv('SLURM_JOB_ID','1'); setenv('CUDA_VISIBLE_DEVICES',['GPU-' uuid]); setenv('PATH',[folder ':' old{3}]);
worker=fullfile(folder,'fixture gpu');
row=struct('name','Tesla P4','id',id,'uuid',uuid,'vendor','NVIDIA Corporation','backend','opencl', ...
    'driver','fixture','architecture','sm_61','pciBusId','0000:03:00.0','computeUnits',20, ...
    'coresFP32',[],'coresFP64',[],'freeBytes',[],'fp64',true);
probe=struct('schemaVersion',1,'status','ok','devices',row,'measurements',[],'message','');
bench=probe; bench.status='partial'; bench.message='Deliberate incomplete case';
bench.measurements=struct('id',id,'precision','single','operation','copy','seconds',0.01,'n',32,'correct',true);
write_exe(worker,['if [ "$1" = bench ]; then printf ''%s\n'' ''' jsonencode(bench) '''; else printf ''%s\n'' ''' jsonencode(probe) '''; fi']);
smi=fullfile(folder,'nvidia-smi');
write_exe(smi,['case " $* " in *" --id=GPU-' uuid ' "*) printf ''%s\n'' ''00000000:03:00.0, GPU-' uuid ', fixture, 8192, 4096, 6.1, Tesla P4'';; *) exit 2;; esac']);
p=struct('worker',worker,'disabledDevices',{{}});
[d,m,n,c]=nf_resource_gpus('bench',p); assert(~c && isscalar(d) && d.usable);
assert(strcmp(d.id,id) && d.computeUnits==20 && d.coresFP32==2560 && d.coresFP64==80 && d.coresTensor==0);
assert(d.freeBytes==4096*2^20 && d.totalBytes==8192*2^20 && ~isempty(d.coreCountSource));
assert(isscalar(m) && m.correct && ~isempty(strfind(strjoin(n),'Deliberate incomplete case')));
p.disabledDevices={id}; [d,m]=nf_resource_gpus('bench',p); assert(~d.usable && isempty(m));
setenv('CUDA_VISIBLE_DEVICES','GPU-11111111-1111-1111-1111-111111111111');
[d,m]=nf_resource_gpus('bench',p); assert(isempty(d) && isempty(m));
setenv('CUDA_VISIBLE_DEVICES','0:3');
[d,m,n]=nf_resource_gpus('bench',p); assert(isempty(d) && isempty(m) && ~isempty(strfind(strjoin(n),'skipped')));
% Even without a Slurm job id, a local visibility mask prevents whole-node
% export. No controller or scheduler-wide GPU query should run in this case.
if exist('unsetenv','builtin'), unsetenv('SLURM_JOB_ID'); else, setenv('SLURM_JOB_ID',''); end
[inventory,node,~,detail]=nf_resource_inventory(p);
assert(~inventory.host.inventoryComplete && ~detail.ready && node(1)=='#');
assert(any(strcmp(inventory.host.restrictionReasons,'restricted GPU visibility')));
setenv('SLURM_JOB_ID','1');
% An AMD allocation permits only the native worker's ROCr/OpenCL identity
% check. The NVIDIA management program should never be invoked in this path.
restore_environment({'CUDA_VISIBLE_DEVICES'},{''}); setenv('ROCR_VISIBLE_DEVICES','GPU-0123456789abcdef');
row.rocrUuid='GPU-0123456789abcdef'; row.vendor='AMD'; row.name='Instinct MI210'; row.architecture='gfx90a';
row.id='opencl-pci-0000:03:00.0'; row.uuid=[]; probe.devices=row;
write_exe(worker,['printf ''%s\n'' ''' jsonencode(probe) '''']);
write_exe(smi,['touch "' folder '/management-called"']);
[d,~,~,c]=nf_resource_gpus('probe',p); assert(~c && isscalar(d) && strcmpi(d.rocrUuid,row.rocrUuid));
assert(exist(fullfile(folder,'management-called'),'file')==0);
setenv('ROCR_VISIBLE_DEVICES','GPU-1111111111111111'); [d,~]=nf_resource_gpus('probe',p); assert(isempty(d));
[s,out]=nf_resource_command({'printf','%s','a''$() b'},2,256); assert(s==0 && strcmp(out,'a''$() b'));
[s,~]=nf_resource_command({'sleep','3'},1,256); assert(s~=0);
end

function write_exe(path,body)
% Stage an executable shell fixture and set its mode before calling it as a synthetic
% resource probe.
f=fopen(path,'wt'); assert(f>=0); fprintf(f,'#!/bin/sh\n%s\n',body); fclose(f);
[s,~]=nf_resource_command({'chmod','700',path},3,1024); assert(s==0);
end

function restore_environment(k,v)
% Reinstate saved GPU visibility and worker environment variables, including
% previously unset entries.
for i=1:numel(k)
    if isempty(v{i}) && exist('unsetenv','builtin'), unsetenv(k{i}); else, setenv(k{i},v{i}); end
end
end

function test_display_metadata()
% Check the normalized GPU fields recovered from synthetic platform display
% inventories against the expected model and device capabilities.
source=nf_resource_gpu_record(); source.id='opencl-unlinked'; source.name='Apple M2 Max';
source.vendor='Apple'; source.usable=true; source.backend='opencl'; source.driver='OpenCL driver';
for value={38,'38'}
    info=struct('sppci_model','Apple M2 Max','sppci_cores',value{1},'spdisplays_vram','64 GB');
    os=nf_resource_display_info('macos',jsonencode(struct('SPDisplaysDataType',info)));
    assert(os.appleGPUCores==38 && strcmp(os.architecture,'Apple M2 Max') && strcmp(os.memoryDomain,'shared') && isnan(os.totalBytes));
    os.freeBytes=100; os.pciBusId='0000:01:00.0'; os.slurmType='example'; os.maxAllocationBytes=90;
    d=nf_resource_describe_gpus(source,os);
    assert(d.appleGPUCores==38 && strcmp(d.memoryDomain,'shared') && strcmp(d.architecture,'Apple M2 Max'));
    assert(strcmp(d.id,'opencl-unlinked') && isempty(d.pciBusId) && isnan(d.freeBytes) && isnan(d.maxAllocationBytes) && isempty(d.slurmType));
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
