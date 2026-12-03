function id = hnf_subject_codes(subject, varargin)
% Return one numeric group code per input observation as a column. Undefined
% categories become NaN and the grouping follows the category ordering.
% Numeric category codes in category order, with missing labels as NaN.
[varargin, arithmeticGuard] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
if ~isempty(varargin), error('NeuroFreq:UnknownOption','Unexpected trailing arguments.'); end
if ~isa(subject,'categorical'), subject = categorical(subject); end
if exist('OCTAVE_VERSION','builtin')
    % Older statistics releases do not support grp2idx on categoricals.
    names = categories(subject);
    names = names(~cellfun(@isempty,names));
    [~,id] = ismember(cellstr(subject(:)),names);
    id(id == 0 | isundefined(subject(:))) = NaN;
else
    id = double(grp2idx(subject(:)));
end
end
