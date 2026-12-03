function test_nf_arithmetic_scope()
% Exercise the root-only dispatcher, nested overrides, exceptions and options
% in the middle of other name/value pairs, including a method named robust.
%
% Check the observable scope before, during and after nested calls, including a call
% that raises an analysis error.
p = path;
before = nf_run(@hnf_arithmetic_enabled);
assert(before);
[outer,inner,after] = nf_run(@nested,'method','robust','arithmetic','standard','progress',0);
assert(~outer && inner && ~after && strcmp(path,p));
assert(nf_run(@hnf_arithmetic_enabled));
try
    nf_run(@fail,'arithmetic','standard');
    error('test:MissingError','Expected the analysis to fail.');
catch err
    assert(strcmp(err.identifier,'test:AnalysisError'));
end
assert(nf_run(@hnf_arithmetic_enabled) && strcmp(path,p));
for bad = {true,0,'unknown',{'standard'}}
    try
        nf_run(@hnf_arithmetic_enabled,'arithmetic',bad{1});
        error('test:MissingError','Expected an invalid option value.');
    catch err
        assert(strcmp(err.identifier,'NeuroFreq:ArithmeticOption'));
    end
end
try
    nf_run(@hnf_arithmetic_enabled,'arithmetic','robust','arithmetic','standard');
    error('test:MissingError','Duplicate option.');
catch err
    assert(strcmp(err.identifier,'NeuroFreq:ArithmeticOption'));
end
end

function [outer,inner,after] = nested(varargin)
% Return the outer, nested and restored mode values while checking unrelated
% name-value options survive parsing.
assert(isequal(varargin,{'method','robust','progress',0}));
outer = hnf_arithmetic_enabled();
inner = nf_run(@hnf_arithmetic_enabled,'arithmetic','robust');
after = hnf_arithmetic_enabled();
end

function fail()
% Raise a known analysis error inside the standard arithmetic scope to exercise
% restoration during unwinding.
assert(~hnf_arithmetic_enabled());
error('test:AnalysisError','Failure inside the selected arithmetic scope.');
end
