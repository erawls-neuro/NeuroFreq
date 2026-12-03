function [power,phase] = hnf_powphase(coefficients, varargin)
% Double power permits squared single coefficients outside the single range.
% For larger host arrays the compiled kernel produces both fields in one pass.
%
% Accept real or complex coefficient arrays of any shape. Return squared
% magnitude in linear units and phase in radians with the same dimensions.
% Standard arithmetic follows the input precision.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
end
if ~hnf_arithmetic_enabled()
    power = abs(coefficients).^2;
    phase = angle(coefficients);
    return
end
if ~isa(coefficients,'gpuArray') && numel(coefficients)>=4096 && ...
        hnf_mex_available('hnf_powphase_mex')
    try
        [power,phase] = hnf_powphase_mex(coefficients);
        return
    catch err
        if ~hnf_mex_load_error(err), rethrow(err); end
    end
end
power = abs(double(coefficients)).^2;
phase = angle(coefficients);
end
