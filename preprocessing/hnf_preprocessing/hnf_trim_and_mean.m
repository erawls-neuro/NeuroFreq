function valore = hnf_trim_and_mean(vettore, varargin)
% HNF_TRIM_AND_MEAN   Computes average value from vector 'vettore' after removing the top 1% of the values
%
% Usage:
%   >> valore=hnf_trim_and_mean(vettore);
%
% Inputs:
%   vettore    - row vector
%
% Outputs:
%   valore     - result
% Count observations independently of vector orientation.
% Append 'arithmetic','standard' to use conventional arithmetic in this call and its helpers.
%
% Discard floor(0.01*N) upper-tail values and average the remaining vector. The
% retained observations are identical across arithmetic modes.

[~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
dim = floor(.01*numel(vettore));
tmp=sort(vettore);
values=tmp(1:(length(vettore)-dim));
if ~isfloat(values), values=double(values); end
valore=hnf_robmean(values(:),1,'includenan');


