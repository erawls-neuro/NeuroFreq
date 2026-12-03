function Results = hnf_ept_TFCE_corr_par(data1, data2, chanlocs, varargin)
% HNF_EPT_TFCE_CORR_PAR  Run the CORR spatial null draws in parallel.
% The inputs, effect-wise maxima, output shapes and test statistic are those
% of hnf_ept_TFCE_corr. Each worker receives the requested arithmetic
% selection. Parallel worker random streams determine the sample of draws.
[varargin, arithmeticGuard] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
Results = hnf_ept_TFCE_corr(data1, data2, chanlocs, varargin{:}, 'parallel', true);
end
