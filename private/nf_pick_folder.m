function folder = nf_pick_folder(prompt, initial)
% uigetdir returns numeric zero when canceled. All callers receive char text.
%
% Return the selected directory or an empty character vector so callers can recognize
% cancellation without interpreting GUI return types.
folder = '';
if ~nf_desktop(), return; end
if nargin < 2 || ~isfolder(initial), initial = pwd; end
selected = uigetdir(initial, prompt);
if ischar(selected), folder = nf_canonical(selected); end
end
