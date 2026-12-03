function [watched,blocking]=nf_deploy_entry(file)
% NF_DEPLOY_ENTRY  Classify release entries for full and warm startup checks.
% Watched files can affect execution. A changed, isolated MEX input can
% disable its compiled target and retain the original interpreted algorithm.
% A changed dispatchable script or analysis asset blocks scientific dispatch.
% Documentation, fixtures and generated deployment state are outside the
% analysis search path. Unsafe links are handled separately by the caller.
file=strrep(file,'\','/');
if ~isempty(regexp(file,'^(docs|tests|demo|tools|dependencies|sandbox|addons|\.github)/','once'))
    watched=false; blocking=false; return
end
% Native test drivers and descriptive files cannot be reached through the
% NF source path. Keep changes to these visible in the full integrity report.
if strncmp(file,'native/tests/',13) || strcmp(file,'native/README.md')
    watched=false; blocking=false; return
end
nativeTree=strncmp(file,'native/',7);
namespace=~isempty(regexp(file,'(^|/)(private|\+[^/]+|@[^/]+)/?$','once'));
executable=~isempty(regexpi(file,'\.(m|p|mlapp|mlx|oct|mex[a-z0-9]*|sh|ps1|r|so|dll|dylib|jar|slx|mdl)$','once'));
asset=~isempty(regexp(file,'^(fileconversion|helpers|phaseamplitudecoupling|preprocessing|setutilities|spectralparameterization|statistics|timefrequency|templates)/','once')) && ...
    ~isempty(regexpi(file,'\.(mat|csv|tsv|json|txt|dat|fdt)$','once'));
nativeSource=~isempty(regexpi(file,'\.(c|cc|cpp|cu|cxx|h|hpp|mm|metal|cl)$','once'));
% The vendor MEX and its release inputs are isolated from the scientific path.
% Their receipt rejects source drift and the MATLAB reference remains available.
isolatedVendor=nativeSource && ~isempty(regexp(file,'^native/vendor/[^/]+$','once'));
blocking=namespace || executable || asset || (nativeTree && ~isolatedVendor);
watched=blocking || nativeSource;
end
