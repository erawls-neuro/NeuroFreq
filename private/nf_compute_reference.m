function [out,p]=nf_compute_reference(op,args,withStatus)
% NF_COMPUTE_REFERENCE  Execute the original host operation and preserve diagnostics.
% Request a Cholesky flag only for callers that requested it. The original
% triangular solves used two-output linsolve with a validated triangle option.
p=[];
switch op
    case 'svdvals', out=svd(args{:});
    case 'chol'
        if withStatus, [out,p]=chol(args{:}); else, out=chol(args{:}); end
    case 'trsm'
        a=args{1}; b=args{2}; side=validatestring(args{3},{'lower','upper'});
        if strcmp(side,'lower'), opts=struct('LT',true); else, opts=struct('UT',true); end
        [out,~]=linsolve(a,b,opts);
    otherwise
        out=feval(op,args{:});
end
end
