function hnf_report(routine,verbosity,level,formatSpec,varargin)
% HNF_REPORT    Print one progress line with the name of the calling routine.
% A 'verbose' level requires an explicitly verbose caller. Other progress
% levels print in auto and verbose modes. A silent caller prints neither.
% formatSpec and optional values follow fprintf formatting conventions.
if strcmp(verbosity,'silent') || (strcmp(level,'verbose') && ~strcmp(verbosity,'verbose'))
    return
end
fprintf('[%s] ',routine);
fprintf([formatSpec,'\n'],varargin{:});
end
