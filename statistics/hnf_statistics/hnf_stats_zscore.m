function [z,constant] = hnf_stats_zscore(x, varargin)
% Center and standardize each observation column using the sample standard
% deviation. Return the constant-column mask so the testing routine can
% reject undefined correlations.
% Standardize finite observation columns without squaring large physical
% units. Center the deviations from an observed value first, so a large
% common offset does not absorb the mean of small representable changes.
[varargin, arithmeticGuard, useRobust] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
if ~isempty(varargin), error('NeuroFreq:UnknownOption','Unexpected trailing arguments.'); end
if ~useRobust
    x = double(x);
    sd = std(x,0,1);
    constant = sd==0;
    z = (x-mean(x,1)) ./ sd;
    return
end
x = hnf_stats_scale(double(x));
x = x - x(1,:);
x = x - mean(x,1);
s = std(x,0,1);
constant = s == 0;
z = x ./ s;
end
