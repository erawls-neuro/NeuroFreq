function s=hnf_rank_spectrum(A,relative,absolute)
% HNF_RANK_SPECTRUM  Singular values for a rank-sensitive scientific decision.
% s=hnf_rank_spectrum(A,relative,absolute) evaluates the economy spectrum.
% Numeric cutoffs are either multiples of the leading singular value or in
% the units of A. Supply [] for an unused family of cutoffs. These values
% guard the decision boundary. The caller still applies its original test.
% A standalone arithmetic installation and the CPU-reference policy use
% the original host SVD. After a vendor values-only SVD, a singular value
% close to a decision boundary triggers the same host calculation.
if exist('nf_compute','file')~=2 || ~nf_compute('enabled','svdvals')
    s=svd(A,'econ');
    return
end
[s,route]=nf_compute('svdvals',A);
if strcmp(route.id,'cpu') || isempty(s), return; end
values=double(s(:)); peak=values(1);
cutoffs=[double(relative(:))*peak; double(absolute(:))];
% Compare in input units. A few tens of dimension-scaled ulps of the
% leading value form a conservative numerical neighborhood. eps(peak)
% in the original precision also respects subnormal single/double values.
margin=32*max(size(A))*double(eps(s(1)));
for cutoff=cutoffs.'
    if any(abs(values-cutoff)<=margin)
        s=svd(A,'econ');
        return
    end
end
end
