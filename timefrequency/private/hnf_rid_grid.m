function [nfft, freqs] = hnf_rid_grid(N, Fs, fRes, varargin)
% The full signed spectrum has nfft equally spaced bins. Keep DC through the
% last nonnegative bin, including Nyquist only when nfft is even.
%
% N counts samples, Fs and fRes are in Hz. Empty fRes returns N nonnegative
% bins. Otherwise the realized spacing is Fs/round(Fs/fRes).
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,3,0); %#ok<NASGU>
end
if isempty(fRes)
    nfft = 2*N-2; % retain the N reported bins from DC through Nyquist
else
    validateattributes(fRes, {'numeric'}, {'scalar','real','finite','positive','<=',Fs/2});
    nfft = round(Fs/fRes);
end
freqs = (0:floor(nfft/2)) .* (Fs/nfft);
end
