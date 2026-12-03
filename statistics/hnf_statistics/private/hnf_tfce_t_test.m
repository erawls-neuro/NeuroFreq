function result = hnf_tfce_t_test(data1,data2,chanlocs,independent,parallel,varargin)
% HNF_TFCE_T_TEST  Common map, adjacency and tail calculation for t tests.
%   Each draw has a single assignment for all locations. Independent groups
%   exchange row labels across the pooled data. Paired observations flip
%   signs on their within-row differences. The outer wrappers fix the null.
[varargin, guard, robust] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
eh = [0.66 2];
count = 1000;
grid = 0;
neighbours = [];
% Historical t-test wrappers allow unknown flags with a printed message.
for i = 1:2:length(varargin)
    key = varargin{i};
    value = varargin{i+1};
    if ~ischar(key), error('Flag arguments must be strings'); end
    switch lower(key)
        case 'e_h', eh = value;
        case 'nperm', count = value;
        case 'flag_ft', grid = value;
        case 'chn', neighbours = value;
        otherwise, disp(['Unknown parameter setting: ' lower(key)])
    end
end
a = double(data1);
b = double(data2);
nA = size(a,1);
channels = size(a,2);
if independent
    data = [a; b];
    if min(nA,size(b,1)) < 2
        error('NeuroFreq:TooFewObservations','Each independent group needs at least two observations.');
    end
    split = {nA};
    observedDraw = 1:size(data,1);
else
    if nA < 2
        error('NeuroFreq:TooFewObservations','A one-sample test requires at least two observations.');
    end
    data = a-b;
    if robust && any(isinf(data(:))) && all(isfinite(a(:))) && all(isfinite(b(:)))
        % Halving both operands leaves t invariant. Only replace columns
        % containing an overflow, so subnormal contrasts elsewhere survive.
        finite = all(isfinite(data),1);
        halfContrast = (a./2) - (b./2);
        data(:,~finite) = halfContrast(:,~finite);
    end
    split = {};
    observedDraw = ones(nA,1);
end
if ~grid && channels ~= length(chanlocs)
    error('Number of channels in data does not equal that of locations file')
end
timer = tic;
if ~grid && isempty(neighbours)
    if channels == 1, neighbours = 1; else, neighbours = ept_ChN2(chanlocs); end
end
native = robust && numel(data) >= 1024 && isreal(data) && ~issparse(data) && ...
    exist('hnf_mex_available','file') == 2 && hnf_mex_available('hnf_permuted_t_mex');
observed = squeeze(hnf_permuted_t_map(data,observedDraw,native,split{:}));
enhanced = hnf_tfce_transformation(observed,neighbours,eh,grid);
maxima = zeros(count,1);
mode = hnf_arithmetic_name(robust);
if parallel
    % Workers may have different MEX paths. Send the selected filename so a
    % worker can reuse its random assignment with the M-file implementation.
    workerMex = '';
    if native, workerMex = which('hnf_permuted_t_mex'); end
    disp('calculating permutations...');
    parfor i = 1:count
        maxima(i) = draw_maximum(data,split,workerMex,neighbours,eh,grid,mode);
    end
else
    fprintf(1,'calculating permutations: %3d%%\n',1);
    for i = 1:count
        maxima(i) = draw_maximum(data,split,native,neighbours,eh,grid,mode);
        fprintf(1,'\b\b\b\b%3.0f%%',100*(i/count));
    end
    fprintf(1,'\n');
end
p = hnf_tfce_pvalues(enhanced,maxima);
result = struct('Obs',observed,'TFCE_Obs',enhanced,'maxTFCE',sort(maxima),'P_Values',p);
toc(timer)
[minimum,index] = min(p(:));
if independent
    fprintf('Peak Welch t = %.4g, TFCE p = %.4g.\n',observed(index),minimum);
else
    [channel,sample] = ind2sub(size(p),index);
    fprintf('Peak significance found at channel %d at sample %d: T(%d) = %s, p = %s\n', ...
        channel,sample,nA-1,num2str(observed(index)),num2str(minimum));
end
end

function maximum = draw_maximum(data,split,native,neighbours,eh,grid,mode)
% Return the largest absolute TFCE statistic for one complete random map.
% Passing the draw to the t kernel keeps fallback from drawing a second time.
n = size(data,1);
if isempty(split)
    assignment = 2 * (rand(n,1) >= 0.5) - 1;
else
    assignment = randperm(n);
end
t = hnf_permuted_t_map(data,assignment,native,split{:},'arithmetic',mode);
map = hnf_tfce_transformation(squeeze(t),neighbours,eh,grid,'arithmetic',mode);
maximum = max(abs(map(:)));
end
