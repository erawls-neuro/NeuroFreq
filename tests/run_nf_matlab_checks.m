function run_nf_matlab_checks()
% Run every MATLAB CI case and report failures together across subsystems.
% Optional provider tests print their own skips. The Octave-only preparation
% test asserts that interpreter explicitly and belongs to the Octave run.
root = fileparts(fileparts(mfilename('fullpath')));
cases = dir(fullfile(root,'tests','test_*.m'));
failed = {};
for k = 1:numel(cases)
    [~,name] = fileparts(cases(k).name);
    if strcmp(name,'test_nf_octave_preprocessing'), continue; end
    fprintf('\nRunning %s\n',name);
    try
        if strcmp(name,'test_nf_install')
            test_nf_install();
        elseif strcmp(name,'test_nf_statistics_modes')
            nf_run(str2func(name),true);
        else
            nf_run(str2func(name));
        end
    catch problem
        failed{end+1} = name; %#ok<AGROW>
        fprintf(2,'FAIL %s\n%s\n',name,getReport(problem,'extended','hyperlinks','off'));
    end
end
if ~isempty(failed)
    error('NeuroFreq:FailedCIChecks','Failed MATLAB checks: %s',strjoin(failed,', '));
end
end
