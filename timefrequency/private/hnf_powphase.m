function [power,phase] = hnf_powphase(coefficients, varargin)
% Double power permits squared single coefficients outside the single range.
% For larger host arrays the compiled kernel produces both fields in one pass.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'standard'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
end
if ~hnf_arithmetic_enabled()
    power = abs(coefficients).^2;
    phase = angle(coefficients);
    return
end
if ~isa(coefficients,'gpuArray') && numel(coefficients)>=4096 && ...
        exist('hnf_mex_available','file')==2 && hnf_mex_available('hnf_powphase_mex')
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
