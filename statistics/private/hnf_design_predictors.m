function design = hnf_design_predictors(input,kind)
% HNF_DESIGN_PREDICTORS  Prepare one design shared across maps and slices.
%   Numeric matrices retain their column order and get X1, X2, ... labels.
%   Tables retain numeric/logical scalar columns and carry dropped labels
%   into the output. Keep the original input for the public result schema.
design.original = input;
design.table = [];
design.dropped = {};
if isa(input,'table')
    design.table = input;
    [design.matrix,design.names,design.dropped] = hnf_design_numeric_columns(input,['nf_' kind '_TFCE']);
else
    design.matrix = input;
    design.names = hnf_design_labels('X',size(input,2));
end
if strcmp(kind,'glm')
    if isempty(design.matrix), error('Design matrix is empty after processing.'); end
    if ~isnumeric(design.matrix), error('Design matrix must be numeric after processing.'); end
end
end

function [X, names, droppedVars] = hnf_design_numeric_columns(T, caller)
% Read numeric and logical scalar columns from a design table, retaining
% input order. Return the double matrix, the retained labels and the omitted
% nonnumeric variable names.

vars = T.Properties.VariableNames;

keepIdx = [];
names = {};
droppedVars = {};

for iV = 1:numel(vars)
    col = T.(vars{iV});

    if isnumeric(col) || islogical(col)
        if size(col, 2) ~= 1
            design_error(caller,'TableVariableBadSize', ...
                'Table variable "%s" must be Nx1 numeric.', vars{iV});
        end

        keepIdx = [keepIdx iV]; %#ok<AGROW>
        names = [names vars(iV)]; %#ok<AGROW>
    else
        droppedVars = [droppedVars vars(iV)]; %#ok<AGROW>
    end
end

if isempty(keepIdx)
    design_error(caller,'NoNumericPredictors',...
        'No numeric predictors found in design table.');
end

X = T{:, keepIdx};
X = double(X);

end

function design_error(caller,suffix,message,varargin)
% Only the correlation API historically attached identifiers to table
% errors. Both functions reject the same inputs with the same messages.
if strcmp(caller,'nf_corr_TFCE')
    error([caller ':' suffix],message,varargin{:});
else
    error(message,varargin{:});
end
end
