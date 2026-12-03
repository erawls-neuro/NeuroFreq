function ranks = nf_resource_rankings(measurements)
% Keep the measured crossover by operation, precision and fixture size.
% No sorting across unrelated workloads or aggregation across precisions.
%
% Sort passing positive finite timings fastest first and keep their device IDs aligned
% with the recorded seconds.
ranks = struct('operation',{},'precision',{},'n',{},'shape',{},'complex',{},'dimension',{},'ids',{},'seconds',{});
valid = measurements([measurements.correct] & isfinite([measurements.seconds]) & [measurements.seconds] > 0);
for i=1:numel(valid)
    a = valid(i);
    if ~isempty(ranks) && any(arrayfun(@(r) same_signature(r,a),ranks))
        continue
    end
    group = valid(arrayfun(@(r) same_signature(r,a),valid));
    [sec,order] = sort([group.seconds]);
    ranks(end+1) = struct('operation',a.operation,'precision',a.precision, ...
        'n',a.n,'shape',a.shape,'complex',a.complex,'dimension',a.dimension, ...
        'ids',{{group(order).id}},'seconds',sec); %#ok<AGROW>
end

function yes = same_signature(a,b)
% Require equality of operation, precision, input size and shape, complexity and
% transform dimension before comparing timings.
yes = strcmp(a.operation,b.operation) && strcmp(a.precision,b.precision) && ...
    a.n==b.n && isequal(a.shape,b.shape) && isequal(a.complex,b.complex) && isequal(a.dimension,b.dimension);
end
end
