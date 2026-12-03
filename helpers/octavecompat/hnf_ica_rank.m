function [n,eigenvalues,tolerance] = hnf_ica_rank(data, centerForRank, varargin)
% Return the minimum of SVD rank and covariance rank, plus the population-
% covariance eigenvalues and the physical cutoff for diagnostics. Data rows
% are channels and columns are observations.
% Preserve the EEGLAB/NF ICA rule: min(SVD rank, population-covariance rank
% at an absolute 1e-7 microvolt-squared cutoff). CenterForRank distinguishes
% NF training rank from hnf_runica's original uncentered SVD rank.
% Append 'arithmetic','standard' to use conventional arithmetic in this call and its helpers.

[~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,0); %#ok<NASGU>
scale = 1;
% Bound raw products in cov without moving ordinary EEG units or thresholds.
if hnf_arithmetic_enabled()
    peak = max(abs(data(:)));
    if peak>sqrt(realmax/size(data,2))/2 || (peak>0 && peak<sqrt(realmin))
        scale = peak;
        data = data./scale;
    end
end
if centerForRank, data = hnf_ica_center(data); end
svdRank = rank(data);
lambda = real(eig(cov(data',1)));
tolerance = 1e-7;
if scale==1
    eigenvalues = lambda;
    covarianceRank = nnz(lambda>tolerance);
else
    % Compare in amplitude units; scale^2 itself need not be representable.
    covarianceRank = nnz(sqrt(max(lambda,0))>sqrt(tolerance)/scale);
    eigenvalues = sign(lambda).*(sqrt(abs(lambda))*scale).^2;
end
n = min(svdRank,covarianceRank);
end
