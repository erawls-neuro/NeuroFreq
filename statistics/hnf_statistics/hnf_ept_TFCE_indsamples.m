function Results = hnf_ept_TFCE_indsamples(data1, data2, chanlocs, varargin)
% HNF_EPT_TFCE_INDSAMPLES  TFCE for Welch t maps from independent groups.
%   The first dimension indexes observations, followed by map dimensions.
%   The draw relabels pooled observations and retains the original group sizes.
%   Set 'nperm' for draw count, 'e_h' for extent/height exponents and
%   'chn' for channel neighbours, or 'flag_ft',1 for a regular grid.
%   Results contains Obs, TFCE_Obs, sorted maxTFCE and corrected P_Values.
%   'arithmetic','robust' scales inputs to protect extreme contrasts.
%   'arithmetic','standard' uses the conventional mean and variance formulas.
%   Serial draws advance the host random stream in iteration order.
%
%   Adapted by Eric Rawls (2023) from ept-TFCE, copyright Armand Mensen (2012).
Results = hnf_tfce_t_test(data1,data2,chanlocs,true,false,varargin{:});
end
