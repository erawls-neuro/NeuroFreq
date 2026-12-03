function [powerFields, phaseFields, wpliFields] = hnf_measure_fields(TF)
% HNF_MEASURE_FIELDS  Identify epochable numeric measurements in an NF TF set.
% Return three sorted column cell arrays of original top-level names. Matching
% is case-insensitive and requires a complete prefix or an underscore.
% Power includes pow, phase includes ph and itpc, and wpli is its own family.
% Nested statistical maps and nonnumeric metadata have different layouts.

fn = fieldnames(TF);

powerFields = {};
phaseFields = {};
wpliFields = {};

for i = 1:numel(fn)

    name = fn{i};
    val = TF.(name);

    if ~isnumeric(val)
        continue
    end

    lname = lower(name);

    if ~isempty(regexp(lname,'^(power|pow)($|_)','once'))
        powerFields{end + 1, 1} = name; %#ok<AGROW>
    elseif ~isempty(regexp(lname,'^(phase|ph|itpc)($|_)','once'))
        phaseFields{end + 1, 1} = name; %#ok<AGROW>
    elseif ~isempty(regexp(lname,'^wpli($|_)','once'))
        wpliFields{end + 1, 1} = name; %#ok<AGROW>
    end

end

powerFields = sort(powerFields);
phaseFields = sort(phaseFields);
wpliFields = sort(wpliFields);

end
