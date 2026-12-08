function Results = hnf_ept_TFCE_corr_par(data1, data2, chanlocs, varargin)
% Use the identical statistic, spatial adjacency and null model in both modes.
% 'arithmetic','standard' (top-level default) or 'arithmetic','robust' selects the arithmetic for this call.
[varargin, arithmeticGuard] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
Results = hnf_ept_TFCE_corr(data1, data2, chanlocs, varargin{:}, 'parallel', true);
end
