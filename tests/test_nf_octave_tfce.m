function test_nf_octave_tfce()
% Known midpoint integrals for connected/disconnected, mixed-sign maps.
%
% Include the sign and connectivity of the integrated cluster statistic in each
% fixture rather than checking magnitudes alone.
root = fileparts(fileparts(mfilename('fullpath')));
p = path;
addpath(fullfile(root,'statistics','hnf_statistics'), ...
    fullfile(root,'helpers','robustarithmetic'), ...
    fullfile(root,'phaseamplitudecoupling','hnf_phaseamplitudecoupling'));
state = rng;
policy = hnf_mex_available('scope',struct());
restore = onCleanup(@() restore_state(p,state,policy)); %#ok<NASGU>
% EPT's positive traversal used to overwrite the next negative seed.
signed = hnf_tfce_transformation([1 -1],1,[1 0],false);
assert(max(abs(signed-[1 -1]))<1e-14);
maps = {[2 0 0;0 2 -2], cat(3,[2 0;0 0],[0 -2;0 2])};
for i=1:numel(maps)
    x = maps{i};
    integral = sum((((0:49)+.5)*2/50).^2)*2/50;
    expected = (double(x>0)*2^.66-double(x<0))*integral;
    enhanced = hnf_tfce_transformation(x,[1 2;2 1],[.66 2],false);
    assert(max(abs(enhanced(:)-expected(:)))<1e-12);
    reversed = hnf_tfce_transformation(-x,[1 2;2 1],[.66 2],false);
    assert(max(abs(reversed(:)+enhanced(:)))<1e-12);
end
% Adjacent points split at h=1. Isolated rows stay separate. A zero
% terminates the row even when a nonzero follows it.
x = [2 1;0 -2];
y = hnf_tfce_integrate(x,[1 0 2;2 0 1],[1 0]);
assert(max(abs(y(:)-[3;0;2;-2]))<1e-12);
% Directed rows use the explicit traversal, following column-major seeds.
y = hnf_tfce_integrate([1;1],[1 2;2 0],[1 0]);
assert(max(abs(y(:)-2))<1e-12);
y = hnf_tfce_integrate([1;1],[1 0;2 1],[1 0]);
assert(max(abs(y(:)-1))<1e-12);
% Exact midpoint extent 8 times the squared-height integral gives
% 2.6664e-321, or 540 units of the least double subnormal. A large
% extent power may itself overflow even when the final integral fits.
check_extremes(@(x,n,e) hnf_tfce_integrate(x,n,e,'arithmetic','robust'));
check_modes(@(x,n,e,r) hnf_tfce_integrate(x,n,e,'arithmetic',hnf_arithmetic_name(r)));
% Inherited arithmetic, nested override, and restoration at the transform.
[~,arithmeticGuard] = hnf_arithmetic_scope({'arithmetic','standard'}); %#ok<ASGLU>
tiny = realmin * eps;
assert(isequal(hnf_tfce_transformation([tiny -tiny],1,[0 0],false),[0 0]));
assert(isequal(hnf_tfce_transformation([tiny -tiny],1,[0 0],false,'arithmetic','robust'),[tiny -tiny]));
assert(~hnf_arithmetic_enabled());
clear arithmeticGuard
% Tiny H=0 statistics still have representable signed integrals.
assert(isequal(hnf_tfce_integrate([tiny -tiny],1,[0 0],'arithmetic','robust'), [tiny -tiny]));
% Dense symmetric, directed, repeated, zero-terminated, and empty rows.
if exist('hnf_tfce_clusters_mex','file') == 3
    check_extremes(@hnf_tfce_clusters_mex);
    check_modes(@hnf_tfce_clusters_mex);
    rng(114,'twister');
    for rows = {[1 2 2;2 1 0;3 0 3],[0 2 1;1 2 0;2 3 0]}
        for sz = {[3 8],[3 4 7],[3 1 4]}
            x = round(randn(sz{1})*8)/8;
            for e = {[.66 2],[1 0],[0 0]}
                for robust = [false true]
                    oracle = hnf_tfce_integrate(x,rows{1},e{1},'arithmetic',hnf_arithmetic_name(robust));
                    hnf_mex_available('scope',[]);
                    value = hnf_tfce_integrate(x,rows{1},e{1},'arithmetic',hnf_arithmetic_name(robust));
                    hnf_mex_available('scope',struct());
                    assert(isequal(size(oracle),size(value)));
                    assert(all(abs(oracle(:)-value(:)) <= 2e-13*(1+abs(oracle(:)))));
                end
            end
        end
    end
    % Guard the neighbouring and dimension-index ABIs and seed sign.
    x = [realmax/100 -realmax/100 0];
    assert(max(abs(hnf_tfce_clusters_mex(x,1,[0 0])-x)) <= max(abs(x))*3e-15);
    assert(isequal(hnf_tfce_clusters_mex([tiny -tiny],1,[0 0]), [tiny -tiny]));
    assert(isequal(hnf_tfce_clusters_mex(zeros(0,2),zeros(0,1),[0 0]),zeros(0,2)));
    x = zeros(1,40000); x(end-1:end) = [1 -1];
    assert(max(abs(hnf_tfce_clusters_mex(x,1,[0 0])-x))<1e-14);
    bad = {@() hnf_tfce_clusters_mex([1 2],2,[1 0]), ...
           @() hnf_tfce_clusters_mex(Inf,1,[0 0]), ...
           @() hnf_tfce_clusters_mex([1 2],1,[0 -1]), ...
           @() hnf_tfce_clusters_mex([1 2],1,[1 0],NaN), ...
           @() hnf_tfce_clusters_mex([1 2],1,[1 0],[false true])};
    for k=1:numel(bad)
        caught=false;
        try, unused=bad{k}(); catch err, caught=strncmp(err.identifier,'NeuroFreq:',10); end %#ok<NASGU>
        assert(caught);
    end
end
fprintf('TFCE signed 2D/3D integrals and adjacency checks passed.\n');
end

function check_modes(fn)
% Compare both arithmetic modes on signed maps and exercise the handling of tiny
% nonzero values.
for robust = [false true]
    value = fn([1 -1],1,[1 0],robust);
    assert(max(abs(value-[1 -1]))<1e-14);
end
% Ordinary midpoint widths underflow here. Range-preserving arithmetic
% keeps the signed result and an overflowed intermediate cluster extent.
tiny = realmin*eps;
assert(isequal(fn([tiny -tiny],1,[0 0],false), [0 0]));
assert(isequal(fn([tiny -tiny],1,[0 0],true), [tiny -tiny]));
assert(all(isinf(fn(ones(1,2)*2^-1000,1,[2000 0],false))));
% When delta is one subnormal, its first midpoint rounds to zero.
% The zero between opposite signs must still have zero cluster extent.
x = [50*tiny 0 -50*tiny];
assert(isequal(fn(x,1,[1 0],false),x));
end

function restore_state(p,state,policy)
% Restore the MEX selection scope, random state and search path after testing
% interpreted and compiled routes.
hnf_mex_available('scope',policy); rng(state); path(p);
end

function check_extremes(fn)
% Use analytic limiting values to test subnormal, zero and infinite results from
% extreme TFCE exponents and amplitudes.
v = fn(ones(1,8)*1e-107,1,[1 2]);
assert(all(v/(realmin*eps) == 540));
v = fn(ones(1,2)*2^-1000,1,[2000 0]);
assert(all(abs(v/2^1000-1)<2e-12));
% For identical E and H the integrand is (extent*height)^E.
% All sampled bases are below one in the first map; some exceed one in
% the second. Opposing infinite logarithmic factors must not cancel to NaN.
v = fn(ones(1,8)*.10,1,[1e308 1e308]); assert(all(v==0));
v = fn(ones(1,8)*.14,1,[1e308 1e308]); assert(all(v==Inf));
end
