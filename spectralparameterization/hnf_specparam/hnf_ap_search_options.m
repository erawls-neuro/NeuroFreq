function options = hnf_ap_search_options()
% HNF_AP_SEARCH_OPTIONS    Return fminsearch tolerances for aperiodic fits.
% Both the initial fit and the fit to the peak-excluded bins use these
% settings. Cache the plain optimset structure to avoid rebuilding it for
% every spectrum in a sensor-by-time map.


persistent cachedOptions

if isempty(cachedOptions)
    cachedOptions = optimset('Display', 'off', 'TolX', 1e-4, ...
        'TolFun', 1e-6, 'MaxFunEvals', 5000, 'MaxIter', 5000);
end

options = cachedOptions;

end
