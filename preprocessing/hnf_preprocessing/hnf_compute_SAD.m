function [rapp,var_front,var_back,mean_front,mean_back] = hnf_compute_SAD(topog, chanlocs, n, varargin)
% hnf_compute_SAD() - Computes Spatial Average Difference feature
%
% Usage:
%   >> [rapp,var_front,var_back,mean_front,mean_back]=hnf_compute_SAD(topog,chanlocs,n);
%
% Inputs:
%   topog      - topographies vector
%   chanlocs   - EEG.chanlocs struct
%   n          - number of ICs
%   nchannels  - number of channels
%
% Outputs:
%   rapp       - SAD values
%   var_front  - Frontal Area variance values
%   var_back   - Posterior Area variance values
%   mean_front - Frontal Area average values
%   mean_back  - Posterior Area average values
%
%
% Append 'arithmetic','standard' to use conventional arithmetic in this call and its helpers.
%
% Return the signed difference of absolute regional means (frontal minus posterior)
% for each IC. Variance outputs use the population normalization within each region.

[~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,3,0); %#ok<NASGU>
nchannels=length(chanlocs);

% Define scalp zones

% Find electrodes in Frontal Area (FA)
dimfront=0; %number of FA electrodes
index1=zeros(1,nchannels); %indexes of FA electrodes

for k=1:nchannels
    if (abs(chanlocs(1,k).theta)<60) && (chanlocs(1,k).radius>0.40) %electrodes are in FA
        dimfront=dimfront+1; %count electrodes
        index1(1,dimfront)=k;
    end
end

% Find electrodes in Posterior Area (PA)
dimback=0;
index3=zeros(1,nchannels);
for h=1:nchannels
    if (abs(chanlocs(1,h).theta)>110)
        dimback=dimback+1;
        index3(1,dimback)=h;
    end
end

if dimfront*dimback==0
    % modification Eric Rawls 9/10/2026 - return warning instead of
    % hard error
    rapp=[];
    var_front=[];
    var_back=[];
    mean_front=[];
    mean_back=[];
    warning('hnf_computeSAD:NoChannels', 'No channels included in some scalp areas. SAD computation aborted.');
    return
end

front = double(topog(1:n,index1(1:dimfront)));
back = double(topog(1:n,index3(1:dimback)));
mean_front = hnf_robmean(front,2,'includenan').';
mean_back = hnf_robmean(back,2,'includenan').';
rapp = abs(mean_front)-abs(mean_back);
% Population variances in manuscript equation 5.
if hnf_arithmetic_enabled()
    var_front = hnf_robstd(front,1,2,'includenan').'.^2;
    var_back = hnf_robstd(back,1,2,'includenan').'.^2;
else
    var_front = var(front,1,2).';
    var_back = var(back,1,2).';
end
