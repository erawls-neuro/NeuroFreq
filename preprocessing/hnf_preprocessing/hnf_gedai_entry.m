function [entry, guard, route] = hnf_gedai_entry(useAccelerators)
% HNF_GEDAI_ENTRY  Select the installed GEDAI entry point or its CPU branch.
% [entry,guard,route] = hnf_gedai_entry(useAccelerators) returns a callable
% with GEDAI's original signature. Keep guard alive through the entire call.
% In GEDAI v1.7, "parallel" controls CPU workers. The high-pass wavelet
% stage separately tries gpuArray whenever gpuDeviceCount is positive.
%
% With accelerators enabled, GEDAI controls its own devices. When the GPU
% count is zero, its original entry already uses CPU. Otherwise a temporary
% copy of the audited v1.7 entry selects its existing CPU code. Its two
% recursive calls must enter the same CPU copy. Its WHICH('GEDAI') lookup
% still points to the installed package's lead field and auxiliary methods.
% The source, notices, parameters and CPU calculations come from the user's
% installation. No global gpuDeviceCount function is shadowed.
%
% route describes whether dispatch used the installed entry point or the supported
% CPU-only adaptation. The cleanup handle controls the lifetime of any temporary code.
entry = @GEDAI;
guard = [];
route = 'installed provider';
if useAccelerators, return; end
if ~isempty(which('gpuDeviceCount'))
    try
        count = gpuDeviceCount();
    catch
        % An unavailable PCT license or driver still permits the CPU entry.
        count = NaN;
    end
    if count == 0
        route = 'installed CPU branch';
        return
    end
end

source = which('GEDAI');
if isempty(source)
    error('nf_preprocess:MissingGEDAI', 'The GEDAI entry point is unavailable.');
end
% The official v1.7 Git blob is 8fe1b942b35a23ad155e1c4ca24e0f688b9e54be.
% The downloadable release asset differs from its Git tag. Each audited
% copy has one GPU branch and two recursive calls. Include both LF/CRLF forms.
known = {'8cb643ae28685525729eeed35287ac2147ab3ff6660557100eff736eeb873b89', ...
         'e29c5130a1c4c6112f003769e709a02d52cf502419cbb07d1b5c4fb7ddaf1e78', ...
         '996621bcc561c70417eebbe99dfb35a49748776b2d7e4e9c7fb1a3f7c73fa649', ...
         'b882479b59e891d7de0b62dbcf58ff74d5427077aff8cb7947231a6dac1355fd'};
folder = tempname;
[ok, message] = mkdir(folder);
if ~ok, error('nf_preprocess:GEDAITemp','%s',message); end
[~, uniquePart] = fileparts(folder);
name = ['hnf_gedai_' regexprep(uniquePart,'[^A-Za-z0-9_]','_')];
guard = onCleanup(@() remove_entry(folder));
% A shared provider may be read-only. Hash a private snapshot, then write
% the derived program to a separate, newly created file in the same folder.
snapshot = fullfile(folder,'upstream.m');
file = fullfile(folder,[name '.m']);
[ok,message] = copyfile(source,snapshot);
if ~ok, error('nf_preprocess:GEDAITemp','Cannot copy GEDAI. %s',message); end
if ~any(strcmp(hnf_file_sha256(snapshot),known))
    error('nf_preprocess:GEDAICPUVersion', ...
        ['CPU isolation on a GPU-visible host requires the published GEDAI v1.7 entry. ' ...
         'Install that release or start MATLAB on a worker with zero visible GPUs.']);
end
% Only these four expressions change. Command history strings keep the
% upstream spelling, and the installed package keeps its own name on path.
text = fileread(snapshot);
text = strrep(text,'=GEDAI(EEGin,',['=' name '(EEGin,']);
text = strrep(text,'= GEDAI(EEG_p1,',['= ' name '(EEG_p1,']);
text = strrep(text,'GEDAI(EEG_reduced,',[name '(EEG_reduced,']);
text = strrep(text,'if gpuDeviceCount > 0','if false');
fid = fopen(file,'wt');
if fid < 0, error('nf_preprocess:GEDAITemp','Cannot write %s.',file); end
writer = onCleanup(@() fclose(fid));
if fprintf(fid,'%s',text) < numel(text)
    error('nf_preprocess:GEDAITemp','Incomplete CPU entry in %s.',file);
end
clear writer
addpath(folder,'-begin');
entry = str2func(name);
route = 'GEDAI v1.7 CPU branch';
end

function remove_entry(folder)
% Release only the path and temporary source owned by this call, also after errors.
%
% Remove the temporary GEDAI adapter directory from the path before deleting its
% private copy on disk.
if any(strcmp(strsplit(path,pathsep),folder)), rmpath(folder); end
if isfolder(folder), rmdir(folder,'s'); end
end
