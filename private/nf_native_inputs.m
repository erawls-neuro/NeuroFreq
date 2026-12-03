function files = nf_native_inputs(source)
% CPU kernels use one translation unit and sibling headers. The GPU gateway
% also compiles its sibling vendor adapter sources as separate units.
%
% Return the translation unit and sibling shared headers used in its build
% fingerprint. A header change must invalidate prior results.
[folder,target]=fileparts(source);
headers = [dir(fullfile(folder,'*.h')); dir(fullfile(folder,'*.hpp')); dir(fullfile(folder,'*.cuh'))];
if strcmp(target,'hnf_vendor_gpu_mex')
    % Compile the platform adapters as separate translation units; fingerprint
    % even the Darwin input on other platforms for one portable release receipt.
    extra = [dir(fullfile(folder,'nf_*.cpp'));dir(fullfile(folder,'nf_*.mm'))];
    headers = [headers;extra];
end
if isempty(headers), files = {source}; return; end
names = sort({headers(~[headers.isdir]).name});
files = [{source}, cellfun(@(n) fullfile(folder,n),names,'UniformOutput',false)];
end
