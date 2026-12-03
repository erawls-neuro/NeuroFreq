function run_nf_branch_checks()
% RUN_NF_BRANCH_CHECKS  Run the release's public MATLAB/Octave test entry points.
% The checks exercise disposable installation fixtures, numeric methods and
% the native gate. MATLAB also exercises its native fitlme model when the
% Statistics toolbox is available. Hardware-dependent tests report a skip
% when their required device, fixture or display is unavailable.
root=fileparts(fileparts(mfilename('fullpath')));
original=path; restore=onCleanup(@() path(original)); %#ok<NASGU>
addpath(root,fullfile(root,'tests'),'-begin');
cases=dir(fullfile(root,'tests','test_*.m'));
for k=1:numel(cases)
    [~,name]=fileparts(cases(k).name);
    if ~exist('OCTAVE_VERSION','builtin') && strcmp(name,'test_nf_octave_preprocessing')
        fprintf('SKIP %s (Octave-specific fixture)\n',name);
        continue
    end
    target=str2func(name);
    % Installation and resource fixtures establish their own root, path and
    % profile. Numerical tests enter through the same scope as a user pipeline.
    if ~isempty(regexp(name,'^test_nf_(resource|deploy|install|provider|dependency|compute_vendor)','once'))
        target();
    elseif strcmp(name,'test_nf_statistics_modes') && ~exist('OCTAVE_VERSION','builtin')
        nf_run(target,true);
    else
        nf_run(target);
    end
    fprintf('Finished %s\n',name);
end
end
