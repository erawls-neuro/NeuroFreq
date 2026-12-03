function out=nf_resource_value(record,key,fallback)
% NF_RESOURCE_VALUE  Read an optional field of a scalar resource record.
% Legacy profiles can lack newer fields. Preserve an existing empty value
% and use the explicit fallback only when the field is absent.
if isstruct(record) && isfield(record,key), out=record.(key); else, out=fallback; end
end
