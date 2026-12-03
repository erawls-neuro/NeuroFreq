function test_nf_gedai_compute_policy(gedaiSource)
% TEST_NF_GEDAI_COMPUTE_POLICY  Check vendor-owned GPU selection and CPU isolation.
% Run with the installed v1.7 GEDAI.m path to also exercise its actual
% high-pass dispatch. The optional fixture intercepts the next stage to
% inspect the wavelet output with deterministic auxiliary functions. It
% does not require a physical GPU, wavelet toolbox, or second runtime.
if nargin == 0, gedaiSource = which('GEDAI'); end
directory = tempname;
mkdir(directory);
oldPath = path;
oldWarnings = warning;
done = onCleanup(@() tidy(directory,oldPath,oldWarnings)); %#ok<NASGU>
aux = fullfile(directory,'auxiliaries');
mkdir(aux);
write(fullfile(directory,'gpuDeviceCount.m'), ...
    'function n=gpuDeviceCount(); global nfGedaiTestCount; n=nfGedaiTestCount; end');
write(fullfile(directory,'gpuArray.m'), ...
    ['function x=gpuArray(x); global nfGedaiTestAttempts; ' ...
     'nfGedaiTestAttempts=nfGedaiTestAttempts+1; error(''nf:testGPU'',''mock device''); end']);
write(fullfile(directory,'GEDAI.m'), ...
    'function x=GEDAI(varargin); x=1; end');
addpath(directory,'-begin');
global nfGedaiTestCount nfGedaiTestAttempts nfGedaiTestBandInput
nfGedaiTestCount=1;
[f,guard] = hnf_gedai_entry(true); assert(isempty(guard) && f()==1);
try
    hnf_gedai_entry(false);
    error('NF:MissingFailure','An unrecognized GPU-aware implementation ran.');
catch problem
    assert(strcmp(problem.identifier,'nf_preprocess:GEDAICPUVersion'));
end
nfGedaiTestCount=0;
[f,guard] = hnf_gedai_entry(false); assert(isempty(guard) && f()==1);
if isempty(gedaiSource)
    fprintf('PASS GEDAI policy. Release-dependent wavelet dispatch skipped (no GEDAI v1.7 supplied).\n');
    return
end
clear f GEDAI
copyfile(gedaiSource,fullfile(directory,'GEDAI.m'),'f');
for name={'stateful_modwt_single_band','modwt_single_band'}
    write(fullfile(aux,[name{1} '.m']), ...
        sprintf('function out=%s(x,w,l,i); out=x/(16+i); end',name{1}));
end
write(fullfile(aux,'GEDAI_per_band.m'), ...
    ['function varargout=GEDAI_per_band(x,varargin); global nfGedaiTestBandInput; ' ...
     'nfGedaiTestBandInput=x; error(''NF:BandProbe'',''wavelet result captured''); end']);
rehash;
e.data = reshape(sin(1:512),2,256); e.chanlocs=struct('labels',{'A','B'},'type',{'MEG','MEG'});
e.nbchan=2; e.trials=1; e.pnts=256; e.srate=64; e.etc=struct();
for k=1:3
    % Start with the upstream CPU reference, then report a device with CPU
    % enforced, then allow the installed provider to attempt its GPU branch.
    nfGedaiTestCount = double(k>1);
    nfGedaiTestAttempts=0; nfGedaiTestBandInput=[];
    [f,guard]=hnf_gedai_entry(k==3);
    derived=functions(f);
    try
        f(e,'auto',12,1,eye(2),false,false,Inf,Inf,'meg',Inf);
        error('NF:MissingProbe','The band fixture did not execute.');
    catch problem
        if ~strcmp(problem.identifier,'NF:BandProbe'), rethrow(problem); end
    end
    assert(~isempty(nfGedaiTestBandInput));
    if k==1, reference=nfGedaiTestBandInput; end
    assert(isequal(reference,nfGedaiTestBandInput));
    assert((nfGedaiTestAttempts>0)==(k==3));
    clear f guard
    if k==2, assert(~isfile(derived.file)); end
end
fprintf('PASS GEDAI 1.7 wavelet input parity and dispatch for visible/hidden GPU and CPU policy.\n');
end

function write(file,line)
% Build a disposable one-function provider probe in the isolated test tree.
fid=fopen(file,'wt'); assert(fid>=0); closeFile=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',line);
end

function tidy(directory,oldPath,oldWarnings)
% Restore vendor-modified warnings and paths, then discard fixtures and counters.
path(oldPath); warning(oldWarnings);
clear global nfGedaiTestCount nfGedaiTestAttempts nfGedaiTestBandInput
if isfolder(directory), rmdir(directory,'s'); end
end
