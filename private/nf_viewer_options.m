function [args,robust,arithmetic] = nf_viewer_options(args,nOptional)
% Capture the selected arithmetic as a value. A live figure can outlast
% the temporary nf_run path and later changes to the active mode.
if nOptional==0 && numel(args)==1 && islogical(args{1}) && isscalar(args{1})
    % The private pooling and scalp helpers receive this stored flag on
    % every redraw. No new scope or package lookup is needed for it.
    robust = args{1};
    args = {};
    return
end
if isempty(which('hnf_arithmetic_arguments'))
    [args,robust,arithmetic] = nf_run(@resolve,args,nOptional);
else
    [args,robust,arithmetic] = resolve(args,nOptional);
end
end

function [args,robust,arithmetic] = resolve(args,nOptional)
[args,~,guard,robust] = hnf_arithmetic_arguments(args,0,nOptional); %#ok<ASGLU>
arithmetic = hnf_arithmetic_name(robust);
end
