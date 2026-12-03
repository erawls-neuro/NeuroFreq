function test_nf_normbase_arithmetic()
% Both paths estimate the same physical power across the same trials before dB.
%
% Compare dB baselines under mean and median aggregation on linear and log scales,
% then exercise a representable dB result with an overflowing direct ratio.
t = struct('times',[-1 0 1],'freqs',8,'scale','linear','ntrls',4,'nsensor',1);
t.power = reshape([2 5 8  4 9 16  3 11 24  7 13 32],1,1,3,4);
for averaging = {'mean','median'}
    joint = {'BaselineTimes',[-1 0],'BaselineMethod','db','AverageMethod',averaging{1},'Verbosity','silent'};
    reduce = str2func(averaging{1});
    reference = reduce(t.power,4);
    expected = 10*log10(reference ./ reduce(reference(:,:,1:2),3));
    for mode = {'robust','standard'}
        tf = nf_normbase(t,joint{:},'arithmetic',mode{1});
        assert(max(abs(tf.power(:)-expected(:)))<1e-11);
        assert(strcmp(tf.normbase.arithmetic,mode{1}));
        x = t; x.power = log10(x.power); x.scale = 'log10';
        tf = nf_normbase(x,'arithmetic',mode{1},joint{:});
        assert(max(abs(tf.power(:)-expected(:)))<1e-11);
        x = nf_normbase(x,'BaselineMethod','none','AverageMethod',averaging{1}, ...
            'Verbosity','silent','arithmetic',mode{1});
        assert(max(abs(x.power(:)-log10(reference(:))))<1e-11);
    end
end
% The ratio overflows even though log10(power)-log10(baseline) is finite.
t.power = repmat(reshape([1e-250 1e-250 1e250],1,1,3),1,1,1,4);
options = {'BaselineMethod','db','BaselineTimes',[-1 0],'Verbosity','silent'};
robust = nf_normbase(t,options{:},'arithmetic','robust');
assert(abs(robust.power(3)-5000)<1e-9);
try
    nf_normbase(t,options{:},'arithmetic','standard');
    error('test:MissingError','The unscaled ratio should overflow.');
catch err
    assert(strcmp(err.identifier,'nf_normbase:InvalidBaselineRatio'));
end
end
