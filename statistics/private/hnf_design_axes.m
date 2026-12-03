function result = hnf_design_axes(result,prefix,chanlocs,freqs,times)
% HNF_DESIGN_AXES  Attach the supplied map axes and the public plotting type.
%   Correlation and GLM output use the same suffixes. The historical chXts
%   suffix covers channel-frequency and channel-time maps alike. Either
%   one-dimensional grid uses ts. Existing consumers rely on these labels.
if ~isempty(times), result.times = times; end
if ~isempty(freqs), result.freqs = freqs; end
if ~isempty(chanlocs), result.chanlocs = chanlocs; end
if ~isempty(chanlocs) && ~isempty(freqs) && ~isempty(times)
    suffix = '_chXfsXts';
elseif ~isempty(chanlocs) && (~isempty(freqs) || ~isempty(times))
    suffix = '_chXts';
elseif ~isempty(freqs) && ~isempty(times)
    suffix = '_tf';
else
    suffix = '_ts';
end
result.type = [prefix suffix];
end
