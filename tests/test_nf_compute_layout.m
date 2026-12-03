function test_nf_compute_layout()
% TEST_NF_COMPUTE_LAYOUT  Check canonical permutations and bitwise qualification.
% A matrix-shaped input can have an explicit trailing singleton axis. An
% inverse request must rank the actual forward axis order of its input.
% Simulated providers exercise independent ranking and numerical rejection.
root=fileparts(fileparts(mfilename('fullpath')));
saved=path; restore=onCleanup(@() path(saved)); %#ok<NASGU>
addpath(root,fullfile(root,'private'));
for kind={'single','double'}
    a=reshape(cast(-14:15,kind{1}),[2 5 3]);
    assert(nf_compute_permute_values(a));
    assert(~nf_compute_permute_values(-cast(0,kind{1})));
    assert(~nf_compute_permute_values(realmin(kind{1})/2));
    assert(~nf_compute_permute_values(cast(NaN,kind{1})));
    order=[3 1 4 2];
    job=nf_compute_permute_job('permute',a,order);
    assert(isequal(job.dims,[2 5 3 1]) && isequal(job.order,order));
    b=nf_compute_permute_execute(@copy,'test',job,{a,order},1e7);
    assert(isequal(typecast(b(:),'uint8'),typecast(reshape(permute(a,order),[],1),'uint8')));
    inv=nf_compute_permute_job('ipermute',b,order);
    c=nf_compute_permute_execute(@copy,'test',inv,{b,order},1e7);
    assert(isequal(c,a));
    assert(isempty(nf_compute_permute_job('permute',a,[1 2 4 3])));
    assert(isempty(nf_compute_permute_job('permute',a,[1 2 2])));
    assert(isempty(nf_compute_permute_job('permute',complex(a,a),order)));
    g=nf_resource_gpu_record(); g.backend='cutensor'; g.id='test'; g.memoryDomain='device';
    g.executionOps={'permute'}; g.freeBytes=1e8; g.totalBytes=1e8;
    p=nf_resource_defaults(); [row,note]=nf_compute_measure_case(g,@copy,p,@() [],0,1e8,'permute',{a,order});
    assert(row.correct && isempty(note));
    [bad,note]=nf_compute_measure_case(g,@wrong,p,@() [],0,1e8,'permute',{a,order});
    assert(~bad.correct && ~isempty(note));
end
end

function y=copy(~,~,x,order,~)
% Simulate an exact provider using the original host reference operation.
y=permute(x,order);
end

function y=wrong(~,~,x,order,~)
% A signed zero that silently changes sign must fail bytewise qualification.
y=permute(x,order); y(y==0)=-cast(0,class(x));
end
