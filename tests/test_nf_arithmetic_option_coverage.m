function test_nf_arithmetic_option_coverage()
% Check the option parser independently of scientific fixture coverage. A
% malformed named choice must fail before validating inputs or starting work.
%
% Use the committed option-coverage inventory to identify functions that must reject
% an unsupported arithmetic value through the public runner.
root = fileparts(fileparts(mfilename('fullpath')));
ledger = fileread(fullfile(root,'docs','arithmetic','evidence','option-coverage.csv'));
paths = regexp(ledger,'(?m)^([^,\r\n]+),[^,\r\n]+,public named option,','tokens');
assert(~isempty(paths),'No public option interfaces in the coverage ledger.');
nf_run(@check_public,paths);
end

function check_public(paths)
% Invoke each listed public interface with an invalid mode and distinguish argument
% validation from a silently ignored option.
for k = 1:numel(paths)
    source = paths{k}{1};
    [~,name,extension] = fileparts(source);
    if strcmp(extension,'.mlapp') || (strcmp(name,'nf_viewerapp') && ...
            endsWith(which(name),'.mlapp'))
        % MATLAB's constructor creates a window; its dedicated viewer suite
        % checks startup arguments and callbacks. Octave's .m is checked here.
        continue
    end
    n = nargin(name);
    assert(n<0,'The public option parser must accept variable inputs: %s',source);
    args = cell(1,-n-1);
    if strcmp(name,'nf_run'), args = {@() 1}; end
    try
        feval(name,args{:},'arithmetic','deliberately_invalid');
    catch err
        assert(strcmp(err.identifier,'NeuroFreq:ArithmeticOption'), ...
            '%s raised %s before rejecting an invalid arithmetic mode.',source,err.identifier);
        continue
    end
    error('NeuroFreq:IgnoredArithmeticOption','%s accepted an unsupported arithmetic mode.',source);
end
end
