function beta = hnf_lsreg_pinv(D,regs, varargin)
%
% GENERAL
% -------
% calculate least-squares regression using Moore-Penrose pseudoinverse.
% dim 1 of data/regs should be subjects/observations, dim2 should be 
% variables 
%
% INPUTS
% ------
% D - matrix of data (DVs). n(subjects) X n(variables).
% regs - matrix of regressors (IVs). n(subjects) X n(variables)
%
% OUTPUT
% ------
% beta - matrix of beta weights resulting from least-squares fit
%
% -----
% E. Rawls, erawls89@gmail.com, rawls017@umn.edu. 
% Nov. 2023
% Copyright (c) 2023 by E. Rawls.
% 
% This program is free software; you can redistribute it and/or modify
% it under the terms of version 3 of the GNU General Public License as 
% published by the Free Software Foundation.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program; if not, write to the Free Software
% Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301 USA

[varargin, arithmeticGuard, useRobust] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
if ~isempty(varargin), error('NeuroFreq:UnknownOption','Unexpected trailing arguments.'); end
if size(D,1) ~= size(regs,1) || size(D,1) < 2 || ...
        any(~isfinite(D(:))) || any(~isfinite(regs(:)))
    error('NeuroFreq:InvalidStandardizedDesign', ...
        'Standardized slopes require matching finite rows and nonconstant predictors.');
end
% A constant outcome has no standardized units; its beta remains NaN.
%standardize
D = hnf_stats_zscore(D);
[regz,constant] = hnf_stats_zscore(regs);
if any(constant)
    error('NeuroFreq:InvalidStandardizedDesign','Standardized predictors must vary.');
end
%make column of 1s for regression
regz = [ones(size(regz,1),1), regz];
%fit glm using pseudoinverse
if useRobust
    beta = hnf_arithmetic_compute('mtimes',hnf_robpinv(regz),D);
else
    beta = hnf_arithmetic_compute('mtimes',pinv(regz),D);
end
%drop intercept
beta = beta(2:end,:);
end