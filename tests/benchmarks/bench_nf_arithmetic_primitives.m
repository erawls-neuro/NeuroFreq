function results = bench_nf_arithmetic_primitives(repeats)
% Time the two arithmetic modes for each public primitive. Set up the normal
% NeuroFreq path first. Reports warm-call medians and absolute differences.
%
% Use the same seeded inputs for both arithmetic modes and specify repeats to control
% the median's sample count. Absolute numerical differences are reported alongside
% timing.
if nargin == 0, repeats = 7; end
savedRng = rng;
restoreRng = onCleanup(@() rng(savedRng)); %#ok<NASGU>
rng(273,'twister');
x = randn(1024,16);
z = x + 1i*randn(size(x));
positive = abs(x)+.1;
p = positive./sum(positive,1);
a = x'*x./size(x,1)+eye(size(x,2));
y = randn(size(x,1),8);
b = randn(size(a,1),8);
fixtures = {
    'abs2',{z}; 'chol',{a}; 'clip',{x,[-1 1]}; 'corr',{x};
    'cov',{x}; 'div',{x,positive}; 'eig',{a}; 'entropy',{p};
    'exp',{x}; 'fisher',{tanh(x)}; 'lerp',{x,positive,.3}; 'log',{positive};
    'logdet',{a}; 'logsumexp',{x}; 'mad',{x}; 'mean',{x};
    'moments',{x}; 'norm',{z}; 'normtail',{x}; 'ols',{x,y};
    'pinv',{x}; 'power',{z}; 'prob',{positive}; 'quantile',{x,[.1 .5 .9]};
    'rank',{x}; 'rms',{z}; 'softmax',{x}; 'solve',{a,b};
    'sqrt',{positive}; 'std',{x}; 'sum',{x}; 'unit',{z};
    'var',{x}; 'whiten',{a}; 'zscore',{x}};
modes = {'standard','robust'};
results = repmat(struct('name','','standard',NaN,'robust',NaN, ...
    'maxAbsDifference',NaN),size(fixtures,1),1);
for i = 1:size(fixtures,1)
    name = fixtures{i,1}; fun = str2func(['hnf_rob' name]); args = fixtures{i,2};
    timings = zeros(repeats,2);
    for j = 0:repeats
        for k = 1+mod([0 1]+j,2)
            timer = tic;
            if strcmp(name,'moments')
                [~,mu,sd] = fun(args{:},'arithmetic',modes{k});
                timingsValue = toc(timer);
                value = [mu;sd];
            elseif strcmp(name,'eig')
                [v,d] = fun(args{:},'arithmetic',modes{k});
                timingsValue = toc(timer);
                value = v*diag(d)*v';
            else
                value = fun(args{:},'arithmetic',modes{k});
                timingsValue = toc(timer);
            end
            if j == 0, exemplar{k} = value; %#ok<AGROW>
            else, timings(j,k) = timingsValue;
            end
        end
    end
    results(i).name = ['hnf_rob' name];
    results(i).standard = median(timings(:,1));
    results(i).robust = median(timings(:,2));
    results(i).maxAbsDifference = max(abs(exemplar{2}(:)-exemplar{1}(:)));
end
end
