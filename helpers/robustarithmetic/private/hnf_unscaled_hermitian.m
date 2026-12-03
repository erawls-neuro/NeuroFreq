function [H,defect] = hnf_unscaled_hermitian(A,policy,tolerance)
% Measure symmetry in the original units for standard arithmetic. Return the
% Hermitian matrix to factor and its relative defect under the selected
% symmetry policy.
% Check the requested Hermitian model and work directly in the input units.
if size(A,1)~=size(A,2), error('hnf:Shape','Expected a square matrix.'); end
if ~any(strcmp(policy,{'check','symmetrize'})), error('hnf:InvalidOption','Unknown symmetry policy.'); end
hnf_la_scalar(tolerance,'symmetryTolerance',0,1);
defect = norm(A-A','fro')/max(norm(A,'fro'),realmin(class(A)));
if strcmp(policy,'check') && defect>tolerance
    error('hnf:NotHermitian','Matrix is not Hermitian within symmetryTolerance.');
end
if isequal(A,A'), H=A; else, H=(A+A')/2; end
end
