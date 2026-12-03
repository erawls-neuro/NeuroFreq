function yes=nf_compute_permitted(policy,op)
% NF_COMPUTE_PERMITTED  Keep GEMM and other rounded operations independently opt-in.
% The permutation adapter is byte-exact on its admitted input domain.
switch op
    case {'mtimes','gemm','cgemm'}, yes=nf_resource_value(policy,'allowNonBitwiseGemm',false);
    case {'permute','ipermute'}, yes=true;
    otherwise, yes=nf_resource_value(policy,'allowNonBitwiseOperations',false);
end
end
