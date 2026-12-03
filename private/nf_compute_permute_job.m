function job=nf_compute_permute_job(op,A,order)
% NF_COMPUTE_PERMUTE_JOB  Describe a packed, real, full single/double axis reorder.
% MATLAB's inverse permutation is a forward reorder by the inverse index
% vector. Store the resulting axis map with the exact input extents so, for
% example, transposing a channels-by-time panel cannot qualify shuffling
% time and trials. A reshape-only change is inexpensive on the host.
job=[];
if ~any(strcmp(op,{'permute','ipermute'})) || ~any(strcmp(class(A),{'single','double'})) || ...
        ~isreal(A) || issparse(A) || isempty(A) || ~isnumeric(order) || ...
        ~isreal(order) || issparse(order) || ~isvector(order)
    return
end
p=double(order(:)'); rank=numel(p);
if rank<ndims(A) || rank<2 || rank>32 || ~isequal(sort(p),1:rank), return; end
if strcmp(op,'ipermute'), [~,p]=sort(p); end
dims=ones(1,rank); dims(1:ndims(A))=size(A);
if isequal(find(dims>1),p(dims(p)>1)), return; end
width=4+4*isa(A,'double'); bytes=numel(A)*width;
if bytes>flintmax/2, return; end
output=dims(p);
while numel(output)>2 && output(end)==1, output(end)=[]; end
job=struct('operation','permute','precision',class(A),'family',['axes' sprintf('-%d',p)], ...
    'dims',dims,'order',p,'requiredOps',{{'permute'}},'work',numel(A), ...
    'outputShape',output,'outputBytes',bytes,'deviceBytes',2*bytes,'largestBytes',bytes);
end
