function records = nf_native_sources(root)
% NF MEX entry points for CPU numerical kernels and the shared vendor GPU gateway.
%
% The returned relative source names define the build targets NF owns and can repair
% during initialization.
folders = {fullfile('phaseamplitudecoupling','hnf_phaseamplitudecoupling'), ...
    fullfile('timefrequency','hnf_timefrequency'),fullfile('native','vendor')};
records = struct('name',{},'source',{});
for k=1:numel(folders)
    entries = dir(fullfile(root,folders{k},'hnf_*_mex.*'));
    for j=1:numel(entries)
        file=entries(j).name;
        if entries(j).isdir || isempty(regexp(file,'^hnf_[A-Za-z0-9_]+_mex\.(c|cpp|cu)$','once')), continue; end
        [~,name]=fileparts(file);
        records(end+1)=struct('name',name,'source',fullfile(folders{k},file)); %#ok<AGROW>
    end
end
end
