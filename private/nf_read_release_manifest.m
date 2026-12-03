function [paths,hashes]=nf_read_release_manifest(root)
% The file is authored on the release builder, never reconstructed by startup.
%
% Return aligned path and SHA-256 arrays. Invalid path syntax, duplicate entries or
% malformed hashes prevent the manifest from serving as a baseline.
file=fullfile(root,'nf_release_manifest.tsv');
if nf_release_link(file) || ~isfile(file)
    error('NeuroFreq:MissingManifest','Release manifest missing or linked: %s',file);
end
rows=regexp(fileread(file),'\r\n|\n','split');
if isempty(rows{end}), rows(end)=[]; end
if numel(rows)<3 || ~strcmp(rows{1},'# NeuroFreq SHA-256 file manifest v1') || ...
        ~strcmp(rows{end},sprintf('# END\t%d',numel(rows)-2))
    error('NeuroFreq:MalformedManifest','Incomplete or unsupported release manifest: %s',file);
end
paths=cell(numel(rows)-2,1); hashes=paths;
for i=1:numel(paths)
    r=rows{i+1};
    if numel(r)<66 || r(65)~=char(9) || isempty(regexp(r(1:64),'^[0-9a-f]{64}$','once')) ...
            || ~nf_release_path(r(66:end)) || strcmp(r(66:end),'nf_release_manifest.tsv')
        error('NeuroFreq:MalformedManifest','Invalid entry on line %d of %s.',i+1,file);
    end
    hashes{i}=r(1:64); paths{i}=r(66:end);
end
if ~isequal(sort(paths),paths) || numel(unique(paths))~=numel(paths)
    error('NeuroFreq:MalformedManifest','Unsorted or duplicate release entries.');
end
if ispc && numel(unique(cellfun(@lower,paths,'UniformOutput',false)))~=numel(paths)
    error('NeuroFreq:MalformedManifest','Case-colliding paths on Windows.');
end
end
