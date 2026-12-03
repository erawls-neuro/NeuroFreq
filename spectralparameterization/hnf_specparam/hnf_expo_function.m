function ys = hnf_expo_function(freqs, params, varargin)
%       Exponential function to use for fitting 1/f, with a 'knee' (maximum at low frequencies).
%
%       Parameters
%       ----------
%       freqs : 1xn array
%           Input x-axis values.
%       params : 1x3 array (offset, knee, exp)
%           Parameters (offset, knee, exp) that define Lorentzian function:
%           ys = offset - log10(abs(knee) + freqs.^exponent)
%
%       Returns
%       -------
%       ys :    1xn array
%           Output values for exponential function.
%
% freqs is positive Hz, params is [offset,knee,exponent] and ys is log10
% power. The optional cached vector is the natural logarithm of freqs.
% Robust mode evaluates the denominator in log space over difficult exponent
% ranges.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,1); %#ok<NASGU>
logFreqs = args{1};
    if inputCount < 3
        logFreqs = log(freqs);
    end

    if ~hnf_arithmetic_enabled()
        ys = params(1) - log10(abs(params(2)) + exp(params(3).*logFreqs));
        return
    end

    % Evaluate log(knee + f^exponent) directly on the log scale.
    % For a zero knee this is exactly the fixed power law.
    logPower = params(3).*logFreqs;
    if params(2) == 0
        logSum = logPower;
    else
        logKnee = log(abs(params(2)));
        logSum = max(logKnee,logPower) + log1p(exp(-abs(logKnee-logPower)));
    end
    ys = params(1) - logSum./log(10);

end
