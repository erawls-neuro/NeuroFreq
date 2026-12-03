function text = hnf_scalar_text(value)
% Return character data for a scalar metadata value or event code. In Octave
% convert numeric and logical scalars directly to preserve their displayed
% labels.
% Convert scalar metadata and event codes to text without a string array.
if ischar(value)
    text = value;
elseif exist('OCTAVE_VERSION','builtin') && (isnumeric(value) || islogical(value))
    if islogical(value)
        names = {'false','true'};
        text = names{1+value};
    else
        text = num2str(value);
    end
else
    text = char(string(value));
end
end
