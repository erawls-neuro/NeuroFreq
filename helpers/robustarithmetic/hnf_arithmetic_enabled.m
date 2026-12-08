function enabled = hnf_arithmetic_enabled(varargin)
% HNF_ARITHMETIC_ENABLED  Current NeuroFreq arithmetic mode on this worker.
%   Query without arguments. HNF_ARITHMETIC_SCOPE uses the setter to restore
%   the enclosing call on normal return and on errors.
persistent current
if isempty(current), current = false; end
enabled = current;
if nargin
    current = varargin{1};
end
end
