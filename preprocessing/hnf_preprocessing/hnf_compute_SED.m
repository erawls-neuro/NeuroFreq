function [out,medie_left,medie_right] = hnf_compute_SED(topog, chanlocs, n, varargin)
% HNF_COMPUTESED  Computes Spatial Eye Difference feature without normalization
%
% Inputs:
%   topog      - topographies vector
%   chanlocs   - EEG.chanlocs struct
%   n          - number of ICs
%   nchannels  - number of channels
%
% Outputs:
%   out        - SED values
%   medie_left - Left Eye area average values
%   medie_right- Right Eye area average values
%
% Append 'arithmetic','standard' to use conventional arithmetic in this call and its helpers.
%
% Return the absolute difference of left and right eye-region map means, along with
% the signed regional means in the input ICA component order.

[~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,3,0); %#ok<NASGU>
nchannels=length(chanlocs);

% Define scalp zones
% Find electrodes in Left Eye area (LE)
dimleft=0; %number of LE electrodes
index1=zeros(1,nchannels); %indexes of LE electrodes
for k=1:nchannels
    if (-61<chanlocs(1,k).theta) && (chanlocs(1,k).theta<-35) && (chanlocs(1,k).radius>0.30) %electrodes are in LE
        dimleft=dimleft+1; %count electrodes
        index1(1,dimleft)=k;
    end
end
% Find electrodes in Right Eye area (RE)
dimright=0; %number of RE electrodes
index2=zeros(1,nchannels); %indexes of RE electrodes
for g=1:nchannels
    if (34<chanlocs(1,g).theta) && (chanlocs(1,g).theta<61) && (chanlocs(1,g).radius>0.30) %electrodes are in RE
        dimright=dimright+1; %count electrodes
        index2(1,dimright)=g;
    end
end
if dimleft*dimright==0
    out = [];
    medie_left = [];
    medie_right = [];
    warning('nf_computeSED:NoChannels','No channels included in some scalp areas.');
    return
end

left = double(topog(1:n,index1(1:dimleft)));
right = double(topog(1:n,index2(1:dimright)));
medie_left = hnf_robmean(left,2,'includenan').';
medie_right = hnf_robmean(right,2,'includenan').';
out = abs(medie_left-medie_right);
