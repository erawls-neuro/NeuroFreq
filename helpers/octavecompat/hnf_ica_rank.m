function [n,eigenvalues,tolerance] = hnf_ica_rank(data,centerForRank)
% Preserve the EEGLAB/NF ICA rule: min(SVD rank, population-covariance rank
% at an absolute 1e-7 microvolt-squared cutoff). CenterForRank distinguishes
% NF training rank from hnf_runica's original uncentered SVD rank.
peak = max(abs(data(:)));
scale = 1;
% Bound raw products in cov without moving ordinary EEG units or thresholds.
if peak>sqrt(realmax/size(data,2))/2 || (peak>0 && peak<sqrt(realmin))
    scale = peak;
    data = data./scale;
end
if centerForRank, data = data-mean(data,2); end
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
