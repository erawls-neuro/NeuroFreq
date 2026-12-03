function hnf_issue_warning(verbosity,identifier,message,varargin)
% HNF_ISSUE_WARNING    Emit an identified NF diagnostic when verbosity permits.
% Pass the validated 'silent', 'auto' or 'verbose' setting and the ordinary
% warning identifier, format string and optional substitution values. Silent
% suppresses display. Estimators retain diagnostic counts in their results.
if ~strcmp(verbosity,'silent')
    warning(identifier,message,varargin{:});
end
end
