function file = nf_make_release_manifest(root)
% NF_MAKE_RELEASE_MANIFEST  Release packaging only. Stage a CLEAN distribution
% from its upstream commit and intended overlays first. This explicit command
% REPLACES the staging tree's manifest; nf_install and nf_init never call it.
% Add this source tree's root and tools directory to the path before calling.
%
% Use a clean staged export as root. The resulting manifest supplies the release
% baseline read by initialization and sandbox checks.
api = fileparts(fileparts(mfilename('fullpath')));
prior=path; guard=onCleanup(@() path(prior)); %#ok<NASGU>
addpath(api,'-begin');
scan=nf_verify_release('inventory',root);
if ~isempty(scan.unsafe) || ~isempty(scan.errors) || isempty(scan.paths)
    error('NeuroFreq:ReleaseBuild','Cannot package an empty, unreadable or linked distribution.');
end
file=fullfile(root,'nf_release_manifest.tsv');
stage=tempname(root);
clean=onCleanup(@() remove_staged(stage)); %#ok<NASGU>
[fid,msg]=fopen(stage,'wb');
if fid<0, error('NeuroFreq:ReleaseBuild','%s',msg); end
try
    fprintf(fid,'# NeuroFreq SHA-256 file manifest v1\n');
    for i=1:numel(scan.paths)
        data=unicode2native(sprintf('%s\t%s\n',scan.hashes{i},scan.paths{i}),'UTF-8');
        if fwrite(fid,data,'uint8')~=numel(data), error('NeuroFreq:ReleaseBuild','Short write.'); end
    end
    fprintf(fid,'# END\t%d\n',numel(scan.paths));
catch problem
    fclose(fid); rethrow(problem)
end
if fclose(fid)~=0, error('NeuroFreq:ReleaseBuild','Could not flush the staged manifest.'); end
[ok,msg]=movefile(stage,file,'f');
if ~ok, error('NeuroFreq:ReleaseBuild','%s',msg); end
end

function remove_staged(file)
% Remove an unpublished temporary manifest after an exception during build or
% promotion.
if isfile(file), delete(file); end
end
