function yes = nf_release_path(name)
% A manifest path is a portable relative path. No absolute/drive paths,
% alternate streams, control bytes, path traversal or ambiguous separators.
%
% Validate the portable path representation before joining it to a distribution root
% or sandbox path.
yes = ischar(name) && isrow(name) && ~isempty(name) && ...
    isempty(regexp(name,'[\\:\x00-\x1f\x7f]|(^|/)(\.{1,2})?(/|$)','once'));
end
