function valid = hnf_is_iclabel_thresholds(value)
% HNF_IS_ICLABEL_THRESHOLDS  Check the optional seven-class ICLabel threshold grid, including its lower and upper probability bounds.
%
% Accept an empty option or a seven-row, two-column class table. An all-NaN row
% disables the threshold for its class.
if isempty(value)
    valid = true;
    return
end
valid = isnumeric(value) && isequal(size(value), [7 2]);
if ~valid
    return
end
for row = 1:7
    pair = value(row, :);
    if all(isnan(pair))
        continue
    end
    if any(~isfinite(pair)) || pair(1) < 0 || pair(2) > 1 || ...
            pair(1) > pair(2)
        valid = false;
        return
    end
end
end
