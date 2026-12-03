function test_nf_statistic_arithmetic_modes()
% Verify direct statistical formulas with the same selections and estimators.
%
% Compare conventional formulas with robust paths on ordinary data and probe incoming
% scaling and accumulation at extreme magnitudes.
plain={'arithmetic','standard'};
x=[1 4;2 7;5 1;12 8];
for flag=[0 1]
    assert(isequal(hnf_robstd(x,flag,1,plain{:}),std(x,flag,1)));
    o=struct('normalization',flag);
    assert(isequal(hnf_robvar(x,1,o,plain{:}),var(x,flag,1)));
end
assert(isequal(hnf_robmean(x,plain{:}),mean(x)));
assert(isequal(hnf_robmean([1e16,1,-1e16],plain{:}),mean([1e16,1,-1e16])));
assert(isequal(hnf_robmean(x,1,struct('method','median'),plain{:}),median(x,1)));
assert(isequal(hnf_robmad(x,1,plain{:}),median(abs(x-median(x,1)),1)));
cut=hnf_robquantile(x,[.25 .75],1,plain{:});
assert(isequal(cut,[1.75 3.25;6.75 7.25]));
wins=min(max(x,cut(1,:)),cut(2,:));
assert(isequal(hnf_robmean(x,1,struct('method','winsor','trim',.25),plain{:}),mean(wins,1)));
opts=struct('method','trim','trim',.25);
[m,info]=hnf_robmean(x,1,opts,plain{:}); sorted=sort(x);
assert(isequal(m,mean(sorted(2:3,:),1)) && isequal(info.usedCount,[2 2]));
[h,meta]=hnf_robmean([-1;0;1;2;100],1,struct('method','huber'),plain{:});
assert(meta.converged && h>0 && h<2);

[zz,mu,s]=hnf_robzscore(x,1,plain{:});
assert(isequal(mu,mean(x,1)) && isequal(s,std(x,0,1)) && isequal(zz,(x-mu)./s));
xc=complex(x,flipud(x));
center=xc-mean(xc,1); C=(center'*center)/(size(xc,1)-1);
assert(isequal(hnf_robcov(xc,plain{:}),C));
d=sqrt(real(diag(C))); r=hnf_robcorr(xc,plain{:});
assert(max(abs(r(:)-reshape(C./(d*d.'),[],1)))<1e-14);
assert(isequal(hnf_robclip(x,[2,7],plain{:}),max(2,min(7,x))));
directCov=hnf_robcov([x;Inf NaN],struct('nonfinite','omit'),plain{:});
assert(norm(directCov-cov(x),'fro')<1e-13);
[~,mu,s]=hnf_robzscore([3;NaN;4;Inf],1,struct('nonfinite','omit'),plain{:});
assert(mu==3.5 && s==std([3;4]));
assert(isinf(hnf_robmean([4;Inf;NaN],1,'omitnan',plain{:})));
assert(hnf_robmean([4;Inf;NaN],1,struct('nonfinite','omit'),plain{:})==4);

q=hnf_robquantile([-realmax;realmax],.5,plain{:});
assert(isinf(q) && hnf_robquantile([-realmax;realmax],.5)==0);
v=hnf_robvar([-1e200;1e200],plain{:});
assert(isinf(v));
vs=hnf_robvar([-1e200;1e200],1,struct('overflow','saturate'),plain{:});
assert(vs==realmax);
c=hnf_robcorr([-1e200 1e200;1e200 -1e200],plain{:});
assert(all(isnan(c(:))));
assert(isequal(hnf_robcorr([-1e200 1e200;1e200 -1e200]),[1 -1;-1 1]));

% Finite moment states can be resumed in either arithmetic mode.
st=hnf_robmoments(x(1:2,:),[]);
[st,m,s]=hnf_robmoments(x(3:4,:),st,plain{:});
assert(isequal(st.count,[4 4]) && max(abs(m-mean(x)))<1e-14 && max(abs(s-std(x)))<1e-14);
[~,m,s]=hnf_robmoments([],st);
assert(max(abs(m-mean(x)))<1e-14 && max(abs(s-std(x)))<1e-14);
[st,m,s]=hnf_robmoments([-realmax;realmax],[],plain{:});
assert(m==0 && isinf(s));
[~,~,s]=hnf_robmoments([],st,plain{:}); assert(isinf(s));
end
