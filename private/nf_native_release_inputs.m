function problem = nf_native_release_inputs(folder,relative,manifest)
% Compare only a pending MEX source and its expected sibling headers against
% the release builder's manifest. FOLDER may be the isolated compiler stage.
%
% Return an explanatory problem string for missing or modified build inputs. An empty
% result permits the build to proceed.
problem='';
relative=strrep(relative,'\','/');
[relativeFolder,name,ext]=fileparts(relative);
prefix=[relativeFolder '/'];
candidates=manifest.paths(strncmp(manifest.paths,prefix,numel(prefix)));
pattern='/[^/]+\.(h|hpp|cuh)$';
if strcmp(name,'hnf_vendor_gpu_mex')
    pattern='(/[^/]+\.(h|hpp|cuh)$|/nf_[^/]+\.(cpp|mm)$)';
end
headers=regexpi(candidates,pattern,'once');
siblings=cellfun(@(p) ~any(p(numel(prefix)+1:end)=='/'),candidates);
expected=[{relative}; sort(candidates(~cellfun('isempty',headers) & siblings))];
inputs=nf_native_inputs(fullfile(folder,[name ext]));
names=cell(size(inputs));
for k=1:numel(inputs)
    [~,stem,ext]=fileparts(inputs{k}); names{k}=[prefix stem ext];
end
if ~isequal(names(:),expected(:))
    problem='Release mismatch in the set of sibling MEX headers (missing or unexpected header).';
    return
end
[present,index]=ismember(names,manifest.paths);
if ~all(present)
    problem=['Unlisted release MEX input: ' names{find(~present,1)}]; return
end
for k=1:numel(inputs)
    if ~isfile(inputs{k}) || ~strcmp(nf_canonical(inputs{k}),inputs{k}) || ...
            ~strcmp(nf_release_sha256(inputs{k}),manifest.hashes{index(k)})
        problem=['Release MEX input is missing, linked, or modified: ' names{k}]; return
    end
end
end
