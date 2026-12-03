function out=nf_compute_permute_execute(gateway,id,job,args,budget)
% NF_COMPUTE_PERMUTE_EXECUTE  Run the qualified layout on original host storage.
% The adapter checks the input bit patterns before allocating GPU memory.
% cuTENSOR's identity with unit scale is exact for normal values and +0.
% Other bit patterns retry MATLAB/Octave's byte-preserving host permutation.
out=gateway('permute',id,args{1},job.order,budget);
if ~strcmp(class(out),job.precision) || ~isreal(out) || ~isequal(size(out),job.outputShape)
    error('NeuroFreq:VendorLayout','Vendor permutation returned an invalid shape or storage type.');
end
end
