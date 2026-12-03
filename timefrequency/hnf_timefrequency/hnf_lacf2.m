function lacf = hnf_lacf2(x, varargin)
% lacf2 -- Type II local autocorrelation function (positive lags only)
% Optionally uses the locally admitted hnf_lacf2_mex kernel.
%
% For N input samples, row k contains conj(x(t))*x(t+k-1). The output has
% mlag rows and N columns. Lags past the right edge are zero. mlag defaults
% to N. Complex inputs retain the phase of the forward lag product.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,1); %#ok<NASGU>
mlag = args{1};
validateattributes(x, {'numeric'}, {'vector','nonempty','nonsparse'});
x = double(x(:));
N = length(x);

if inputCount < 2 || isempty(mlag)
    mlag = N;
end

validateattributes(mlag, {'numeric'}, {'scalar','integer','real','positive','finite'});
if mlag > N
    error('mlag must be <= length(x).');
end

if hnf_mex_available('hnf_lacf2_mex')
    try
        lacf = hnf_lacf2_mex(x,double(mlag));
        return
    catch err
        if ~hnf_mex_load_error(err), rethrow(err); end
    end
end

% MATLAB fallback: original Jeff O''Neill logic
lacf = zeros(mlag, N);

for t = 1:N
    mtau = min(mlag, N - t + 1);
    lacf(1:mtau, t) = conj(x(t)) .* x(t:t + mtau - 1);
end

end
