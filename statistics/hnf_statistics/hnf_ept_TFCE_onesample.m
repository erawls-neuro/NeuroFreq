function Results = hnf_ept_TFCE_onesample(data1, data2, chanlocs, varargin)
% HNF_EPT_TFCE_ONESAMPLE  TFCE for one-sample t maps from sign-flipped paired contrasts.
%   The first dimension indexes observations, followed by map dimensions.
%   Each draw applies one sign to the entire map of each observation.
%   Set 'nperm' for draw count, 'e_h' for extent/height exponents and
%   'chn' for channel neighbours, or 'flag_ft',1 for a regular grid.
%   Results contains Obs, TFCE_Obs, sorted maxTFCE and corrected P_Values.
%   'arithmetic','robust' scales inputs to protect extreme contrasts.
%   'arithmetic','standard' uses the conventional mean and variance formulas.
%   Serial draws advance the host random stream in iteration order.
%
%   Adapted by Eric Rawls (2023) from ept-TFCE, copyright Armand Mensen (2012).
Results = hnf_tfce_t_test(data1,data2,chanlocs,false,false,varargin{:});
end
