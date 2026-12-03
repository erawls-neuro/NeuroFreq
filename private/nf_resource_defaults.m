function policy = nf_resource_defaults(cacheDir)
% Start with fillable fields so an edited user script can override one setting.
%
% Defaults initialize the host policy before NF applies overrides in the local
% settings file.
if nargin < 1, cacheDir = ''; end
policy = struct('useAccelerators',true,'allowNonBitwiseGemm',false,'allowNonBitwiseOperations',false,'preferredDevice','', ...
    'memoryFraction',0.80,'disabledDevices',{{}},'extraGemmShapes',zeros(0,3), ...
    'extraFftShapes',zeros(0,4),'extraFft2Shapes',zeros(0,5),'extraConvShapes',zeros(0,2), ...
    'extraCholSizes',zeros(0,1),'extraTrsmShapes',zeros(0,2),'extraSvdShapes',zeros(0,2),'extraPermuteCases',{cell(0,2)},'cacheDir',cacheDir);
end
