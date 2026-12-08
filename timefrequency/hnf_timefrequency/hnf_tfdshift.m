function out = hnf_tfdshift(in, varargin)
% tfdshift -- Shift the spectrum of a TFD by pi radians.
%
%  Usage
%    out = tfdshift(in)
%
%  Inputs
%    in   time-frequency distribution
%
%  Outputs
%    out  shifted time-frequency distribution
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'standard'.

% Copyright (C) -- see DiscreteTFDs/Copyright

if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
end
narginchk(1,Inf);
out = fftshift(in,1);
end
