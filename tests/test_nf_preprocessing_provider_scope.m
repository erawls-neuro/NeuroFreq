function test_nf_preprocessing_provider_scope()
% TEST_NF_PREPROCESSING_PROVIDER_SCOPE  Run a detector from a renamed provider.
% Deployment establishes the active path. nf_thresh must call that function,
% retain its channel-by-trial decisions, and reject malformed returned masks.
% Both providers use the same entry name so this also detects a regression to
% per-call rejection of otherwise valid, deliberately scoped provider paths.
root=tempname; mkdir(root); a=fullfile(root,'selected'); b=fullfile(root,'other');
mkdir(a);mkdir(b); oldPath=path;
done=onCleanup(@() cleanup(root,oldPath)); %#ok<NASGU>
entry=fullfile(a,'pop_eegthresh.m'); write(entry, ...
    ['function e=pop_eegthresh(e,~,channels,lo,hi,varargin); ' ...
     'e.reject.rejthreshE=reshape(any(e.data(channels,:,:)>hi | e.data(channels,:,:)<lo,2),numel(channels),e.trials); end']);
write(fullfile(b,'pop_eegthresh.m'), ...
    'function e=pop_eegthresh(e,varargin); e.reject.rejthreshE=true(9,8); end');
% An installed EEGLAB checker can add unrelated fixture requirements.
write(fullfile(a,'eeg_checkset.m'),'function e=eeg_checkset(e,varargin);end');
addpath(b,'-begin');addpath(a,'-begin');
e.data=zeros(3,32,4);e.data(2,13,3)=167;
e.nbchan=3;e.pnts=32;e.trials=4;e.srate=128;e.xmin=0;e.xmax=31/128;
e.chanlocs=struct('labels',{'Fz','Cz','Oz'});
args={125,[],[],[],false,2,{},'detectors',{'amplitude'}, ...
      'repairOptions',struct('epochAction','mark')};
[~,rejected,info]=nf_thresh(e,args{:});
expected=false(3,4);expected(2,3)=true;
assert(~any(rejected) && isequal(info.masks.voltage,expected));
assert(strcmp(info.provenance.paths{1},entry) && ~info.provenance.codeIdentityVerified);
assert(isequal(info.provenance.sha256,{''}));
rmpath(a);clear pop_eegthresh
try
    nf_thresh(e,args{:});
    error('NF:MaskAccepted','Invalid provider output was accepted.');
catch problem
    assert(strcmp(problem.identifier,'nf_thresh:InvalidRejectionFlags'));
end
end

function write(file,line)
% Install a one-line provider fixture in the disposable directory.
fid=fopen(file,'wt'); assert(fid>=0); done=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',line);
end

function cleanup(root,oldPath)
% Restore provider precedence before deleting the two installations.
path(oldPath);
if isfolder(root),rmdir(root,'s');end
end
