function result = test_hnf_extreme_fullrank()
% Check retained directions in physical units. Scaling a residual by only
% the largest singular value would allow the small direction to disappear.
%
% Test solutions against representable components of extreme-scale full-rank systems
% to catch the loss of smaller directions.
A = [1e200 1e-225;1e200 -1e-225];
P = hnf_robpinv(A,1e-230);
assert(norm(diag([1e200,1e-225])*P - [.5 .5;.5 -.5],inf) < 2e-13);
X = hnf_robsolve(A,A,struct('relativeTolerance',0));
assert(norm(X-eye(2),inf) < 2e-13);
A = [0 1e300;1e-250 0];
P = hnf_robpinv(A,0);
assert(norm(A*P-eye(2),inf) < 2e-13);
X = hnf_robsolve(A,[1e300;1e-250],struct('relativeTolerance',0));
assert(norm(X-[1;1],inf) < 2e-13);
% A tall, fully observed subspace with a small-unit direction, and its
% wide transpose (minimum norm). The response-unit scales cancel exactly.
T = [1 1;1 -1;2 0].*[1e190,1e-225];
P = hnf_robpinv(T,0);
expected = pinv([1 1;1 -1;2 0]);
assert(norm(diag([1e190,1e-225])*P-expected,'fro') < 2e-13);
P = hnf_robpinv(T',0);
assert(norm(P*diag([1e190,1e-225])-expected','fro') < 2e-13);
[~,info] = hnf_robpinv(T,1e-200);
assert(info.rank == 1);
result = struct('passed',true,'suite','hnf_extreme_fullrank');
end
