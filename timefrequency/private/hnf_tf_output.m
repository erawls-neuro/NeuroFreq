function output = hnf_tf_output(values, varargin)
% Keep frequency, time, and trial axes intact, even when only one frequency
% or one STFT frame is requested. NF omits only a singleton sensor axis.
%
% Input order is sensor x frequency x time x trial. A single sensor becomes
% frequency x time x trial. Trailing singleton dimensions follow normal
% MATLAB size conventions.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
end
if size(values,1) == 1
    output = reshape(values, size(values,2), size(values,3), size(values,4));
else
    output = values;
end
end
