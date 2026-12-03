function names = hnf_design_labels(prefix,count)
% Return a row of numbered condition or design labels in input order.
% Preserve the 1-by-0 cell shape for a design with zero columns.
names = cell(1,count);
for j = 1:count
    names{j} = [prefix num2str(j)];
end
end
