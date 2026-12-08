function test_nf_arithmetic_scope()
% Exercise the root-only dispatcher, nested overrides, exceptions and options
% in the middle of other name/value pairs, including a method named robust.
p = path;
% Omission at the top level selects standard arithmetic. Each nested
% value is inherited until an explicit inner call overrides it.
assert(~nf_run(@hnf_arithmetic_enabled));
for selected = {'standard','robust'}
    [outer,inner,after] = nf_run(@nested,'method','robust','arithmetic',selected{1},'progress',0);
    expected = strcmp(selected{1},'robust');
    assert(outer==expected && inner~=outer && after==outer && strcmp(path,p));
    assert(~nf_run(@hnf_arithmetic_enabled));
end
try
    nf_run(@fail,'arithmetic','robust');
    error('test:MissingError','Expected the analysis to fail.');
catch err
    assert(strcmp(err.identifier,'test:AnalysisError'));
end
assert(~nf_run(@hnf_arithmetic_enabled) && strcmp(path,p));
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
assert(isequal(varargin,{'method','robust','progress',0}));
outer = hnf_arithmetic_enabled();
assert(nf_run(@hnf_arithmetic_enabled)==outer);
inner = nf_run(@hnf_arithmetic_enabled,'arithmetic',hnf_arithmetic_name(~outer));
after = hnf_arithmetic_enabled();
end

function fail()
assert(hnf_arithmetic_enabled());
error('test:AnalysisError','Failure inside the selected arithmetic scope.');
end
