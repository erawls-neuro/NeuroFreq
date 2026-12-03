function charge=nf_compute_host_staging(g)
% NF_COMPUTE_HOST_STAGING  Does the vendor staging allocation also use host RAM?
% MPS uses CPU-visible shared/managed MTLBuffers, including on discrete Macs.
% For other libraries, shared or unknown memory domains receive both charges.
charge=strcmpi(nf_resource_value(g,'backend',''),'mps') || ...
    ~strcmpi(nf_resource_value(g,'memoryDomain','unknown'),'device');
end
