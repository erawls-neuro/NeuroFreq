function out = hnf_tfdshift(in, varargin)
% tfdshift -- Shift the spectrum of a TFD by pi radians.
%
%  Usage
%    out = hnf_tfdshift(in)
%
%  Inputs
%    in   time-frequency distribution
%
%  Outputs
%    out  shifted time-frequency distribution
%
% Frequency occupies the first axis. fftshift moves DC to
% floor(size(in,1)/2)+1 for even and odd row counts and preserves every time
% column.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

% Copyright (C) -- see DiscreteTFDs/Copyright

if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
end
narginchk(1,Inf);
out = fftshift(in,1);
end
