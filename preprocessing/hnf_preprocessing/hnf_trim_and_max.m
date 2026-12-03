function valore = hnf_trim_and_max(vettore, varargin)
% HNF_TRIM_AND_MAX   Computes max value from vector 'vettore' after removing the top 1% of the values
%
% Usage:
%   >> valore=hnf_trim_and_max(vettore);
%
% Inputs:
%   vettore    - row vector
%
% Outputs:
%   valore     - result
% Count observations independently of vector orientation.
% Append 'arithmetic','standard' to use conventional arithmetic in this call and its helpers.
%
% Sort the vector and discard floor(0.01*N) samples from its upper tail. For fewer
% than 100 values this returns the ordinary maximum.

[~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
dim = floor(.01*numel(vettore));
tmp=sort(vettore);
valore= tmp(length(vettore)-dim);


