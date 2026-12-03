function policy = nf_resource_defaults(cacheDir)
% Start with fillable fields so an edited user script can override one setting.
%
% Defaults initialize the host policy before NF applies overrides in the local
% settings file.
if nargin < 1, cacheDir = ''; end
policy = struct('useAccelerators',true,'allowNonBitwiseGemm',false,'preferredDevice','', ...
    'memoryFraction',0.80,'disabledDevices',{{}},'extraGemmShapes',zeros(0,3), ...
    'cacheDir',cacheDir);
end
