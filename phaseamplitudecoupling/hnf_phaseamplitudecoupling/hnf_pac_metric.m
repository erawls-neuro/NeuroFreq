function varargout = hnf_pac_metric(useMex,native,interpreted,angles,weights,varargin)
% HNF_PAC_METRIC    Evaluate a PAC metric on double sample columns.
% The public MI, MVL and circular-linear wrappers pass their native and
% interpreted function handles, radians, weights, and (for MI) bin count.
% Pass through the metric's requested outputs. Only binary loader failures
% permit retrying the interpreted reference on the same observations.
% MI may also supply a positional bin count. Leave it intact while parsing
% an explicit arithmetic override for callers of this shared helper.
if numel(varargin) > 1
    [varargin,arithmeticGuard] = hnf_arithmetic_scope(varargin); %#ok<NASGU>
end
angles = double(angles);
weights = double(weights);
if useMex && hnf_arithmetic_enabled() && hnf_mex_available(func2str(native))
    try
        [varargout{1:nargout}] = native(angles,weights,varargin{:});
        return
    catch failure
        if ~hnf_mex_load_error(failure), rethrow(failure); end
        warning('NeuroFreq:PACNativeLoad','Could not load %s. Using %s.',func2str(native),func2str(interpreted));
    end
end
[varargout{1:nargout}] = interpreted(angles,weights,varargin{:});
end
