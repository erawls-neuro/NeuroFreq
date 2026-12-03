function [slurmText,gresText,details,files] = nf_collect_node(outputDir,varargin)
% NF_COLLECT_NODE  Review the current compute node from MATLAB or Octave.
% Add the NeuroFreq root and this example's directory to the search path.
% [sc,gc,d] = nf_collect_node() returns the two texts and their review status.
% [sc,gc,d,paths] = nf_collect_node(stage,'NodeName','lab01') also saves them
% in a new subdirectory of an EXISTING administrator-owned staging directory.
% Extra options go to nf_resource_slurm. Earlier captures are kept. Only
% d.ready == true gives active candidate declarations for site validation.
%
% Shell example on hosts sharing /shared/NF and /shared/nf-resource-admin:
%   for node in lab01 lab02; do
%     ssh "$node" "octave -qf --path /shared/NF:/shared/nf-resource-admin --eval \"nf_collect_node('/shared/nf-staging')\""
%   done
% Run directly on whole compute nodes outside scheduler allocations. Inspect
% each status and validate staged declarations on the node using slurmd -G.
% This example never installs files into the site's Slurm configuration.
%
% This entry point can return text without writing files. When an output directory is
% supplied, review both scheduler fragments alongside the node diagnostics.
if nargin<1, outputDir=''; end
if isstring(outputDir) && isscalar(outputDir), outputDir=char(outputDir); end
if ~ischar(outputDir) || (~isempty(outputDir) && (~isrow(outputDir) || ~isfolder(outputDir)))
    error('NeuroFreq:StagingDirectory','Supply an existing staging directory.');
end
r=nf_resource_inventory();
[slurmText,gresText,details]=nf_resource_slurm(r,varargin{:});
files=struct('directory','','slurm','','gres','');
if ~isempty(outputDir)
    % Build both files privately, then publish the uniquely named directory.
    work=tempname(outputDir);
    [~,suffix]=fileparts(work);
    host=regexprep(details.node,'[^A-Za-z0-9_.-]','_');
    if isempty(host), host='unknown-host'; end
    destination=fullfile(outputDir,[host '-' suffix]);
    [ok,msg]=mkdir(work);
    if ~ok || ~isempty(msg), error('NeuroFreq:StagingDirectory','Could not create fresh staging area: %s',msg); end
    guard=onCleanup(@() removeWork(work));
    writeText(fullfile(work,'slurm.conf.fragment'),slurmText);
    writeText(fullfile(work,'gres.conf.fragment'),gresText);
    if exist(destination,'file') || exist(destination,'dir')
        error('NeuroFreq:StagingCollision','The newly named destination already exists.');
    end
    [ok,msg]=movefile(work,destination);
    if ~ok, error('NeuroFreq:StagingDirectory','Could not publish the capture: %s',msg); end
    clear guard
    files=struct('directory',destination,'slurm',fullfile(destination,'slurm.conf.fragment'), ...
        'gres',fullfile(destination,'gres.conf.fragment'));
end
if nargout==0
    if details.ready, state='ready for site validation';
    elseif details.hasCandidate, state='commented candidate';
    else, state='diagnostics only'; end
    fprintf('%s: %s\n',details.node,state);
    if isempty(outputDir), fprintf('%s%s',slurmText,gresText);
    else, fprintf('%s\n%s\n',files.slurm,files.gres); end
    for i=1:numel(details.diagnostics), fprintf('%s\n',details.diagnostics{i}); end
end
end

function writeText(path,value)
% Write the complete fragment in binary mode and check the byte count and final close
% before publishing it.
[fid,msg]=fopen(path,'wb');
if fid<0, error('NeuroFreq:StagingWrite','Could not open staging file: %s',msg); end
try
    n=fprintf(fid,'%s',value);
catch err
    fclose(fid); rethrow(err)
end
status=fclose(fid);
if n~=numel(value) || status~=0, error('NeuroFreq:StagingWrite','Incomplete write to %s.',path); end
end

function removeWork(work)
% Remove the private staging folder and any unfinished node artifacts.
if isfolder(work), rmdir(work,'s'); end
end
