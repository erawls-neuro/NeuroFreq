function Results = hnf_ept_TFCE_corr(data1, data2, chanlocs, varargin)
% HNF_EPT_TFCE_CORR  Spatially corrected Pearson correlations.
%
%  DATA
%  ----
% Rows of both inputs correspond to the same independent observations.
% 'corr_mode','predictors' computes a map per predictor. 'pointwise' pairs
% corresponding columns of equal-shaped inputs. 'auto' chooses pointwise for
% equal multi-column shapes. All tested columns must be finite and
% nonconstant.
% One random row permutation is shared across all locations of a map. The
% largest absolute TFCE statistic from each draw forms that effect's
% reference distribution. Results contains Obs, TFCE_Obs, sorted maxTFCE,
% P_Values and predictorMode. A single predictor has no leading effect axis.
%
% 'arithmetic','robust' uses stabilized column standardization. 'standard'
% uses ordinary means and standard deviations. nperm, parallel, flag_ft, chn
% and e_h follow hnf_tfce_options.
%
% Adapted by Eric Rawls (2023) from ept-TFCE, copyright Armand Mensen (2012).
[varargin, arithmeticGuard, useRobust] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
[eh, count, grid, neighbours, parallel, corrMode] = hnf_tfce_options(data1, chanlocs, varargin{:});
n = size(data1,1);
if n < 3 || size(data2,1) ~= n || any(~isfinite(data1(:))) || any(~isfinite(data2(:)))
    error('NeuroFreq:CorrelationData', 'Supply at least three finite, paired rows in data and predictors.');
end
dims = size(data1);
spatial = dims(2:end);
[Z,constantZ] = hnf_stats_zscore(data1(:,:));
[X,constantX] = hnf_stats_zscore(data2(:,:));
if any(constantZ) || any(constantX)
    error('NeuroFreq:UndefinedCorrelation', 'Pearson correlation is undefined for constant inputs.');
end
pointwise = strcmpi(corrMode,'pointwise') || ...
    (strcmpi(corrMode,'auto') && isequal(size(data1),size(data2)) && size(X,2)>1);
if pointwise
    if ~isequal(size(data1),size(data2))
        error('NeuroFreq:CorrelationMaps','Pointwise correlation requires two maps with identical axes.');
    end
    r = sum(X .* Z,1)/(n-1);
    corrMode = 'pointwise';
else
    if ~ismatrix(data2), error('NeuroFreq:CorrelationDesign','Predictor design must be a matrix.'); end
    r = hnf_arithmetic_compute('mtimes',X',Z) / (n-1);
    corrMode = 'predictors';
end
r = max(-1,min(1,r)); % Clamp floating-point excursions around exact +/-1.
observed = zeros(size(r));
null = zeros(count, size(r,1));
for k = 1:size(r,1)
    if pointwise, design = X; else, design = X(:,k); end
    map = squeeze(reshape(r(k,:), [1 spatial]));
    temp = hnf_tfce_transformation(map, neighbours, eh, grid);
    observed(k,:) = temp(:)';
    if parallel
        parfor b = 1:count
            null(b,k) = corr_draw(design, Z, spatial, neighbours, eh, grid,useRobust);
        end
    else
        for b = 1:count
            null(b,k) = corr_draw(design, Z, spatial, neighbours, eh, grid,useRobust);
        end
    end
end
p = zeros(size(observed));
for k = 1:size(r,1), p(k,:) = hnf_tfce_pvalues(observed(k,:), null(:,k)); end
shape = [size(r,1), spatial];
Results = struct('Obs',reshape(r,shape),'TFCE_Obs',reshape(observed,shape), ...
    'maxTFCE',sort(null,1),'P_Values',reshape(p,shape),'predictorMode',corrMode);
if size(r,1) == 1 % Preserve the original single-predictor shape.
    Results.Obs = squeeze(Results.Obs);
    Results.TFCE_Obs = squeeze(Results.TFCE_Obs);
    Results.P_Values = squeeze(Results.P_Values);
end
end

function maximum = corr_draw(x, Z, spatial, neighbours, eh, grid,useRobust)
% Permute predictor rows once for the complete map, standardize by n-1 and
% return the largest absolute enhanced coefficient. The worker receives its
% arithmetic mode explicitly.
n = size(x,1);
permuted = x(randperm(n),:);
if size(x,2) == 1, coef = hnf_arithmetic_compute('mtimes',permuted',Z) / (n-1);
else, coef = sum(permuted .* Z,1) / (n-1); end
coef = max(-1,min(1,coef));
map = squeeze(reshape(coef,[1 spatial]));
enhanced = hnf_tfce_transformation(map, neighbours, eh, grid,'arithmetic',hnf_arithmetic_name(useRobust));
maximum = max(abs(enhanced(:)));
end
