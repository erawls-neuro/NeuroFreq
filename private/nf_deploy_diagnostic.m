function text=nf_deploy_diagnostic(report)
% Keep individual release paths available to both the installer and nf_run.
%
% Construct a compact diagnostic from the full integrity report, including affected
% paths or the reason the release could not be verified.
if ~report.integrity.verified
    problem=report.integrity.problem;
    if isempty(problem) && ~isempty(report.integrity.errors), problem=report.integrity.errors{1}; end
    text=sprintf('Could not verify the NF release in %s. %s Inspect the release files and run nf_init again.',report.root,problem);
    return
end
files=report.blockingFiles;
listed=strjoin(files(1:min(5,numel(files))),', ');
text=sprintf(['NF detected %d changed, missing, or unexpected runtime file(s): %s. ' ...
    'See nf_init().integrity for the full inventory. Preserve your edits in the sandbox, ' ...
    'restore the distributed files, then run nf_init again.'],numel(files),listed);
end
