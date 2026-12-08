function test_nf_arithmetic_primitives_modes()
% Every public arithmetic primitive accepts the trailing option, independently
% of its optional positional inputs. Ordinary results have independent oracles.
x=[1;2;5;8]; a=[4 1;1 3]; X=[1 3;4 -1;2 2;5 4];
w=[.1;.2;.7]; z=[-1;.5;1.5]; complexX=x+1i*(1:4)';
[vectors,values]=eig(a);
wh=vectors*diag(1./sqrt(diag(values)))*vectors';
cases={
    'abs2',{complexX},abs(complexX).^2;
    'chol',{a},chol(a,'lower');
    'clip',{x,[2 5]},min(max(x,2),5);
    'corr',{X},corrcoef(X);
    'cov',{X},cov(X);
    'div',{x,2},x./2;
    'entropy',{w},-sum(w.*log(w));
    'exp',{z},exp(z);
    'fisher',{w},atanh(w);
    'lerp',{[1;3],[4;1],.2},[1;3]+.2*([4;1]-[1;3]);
    'log',{x},log(x);
    'logdet',{a},log(abs(det(a)));
    'logsumexp',{z},log(sum(exp(z)));
    'mad',{x},median(abs(x-median(x)));
    'mean',{x},mean(x);
    'norm',{complexX},sqrt(sum(abs(complexX).^2));
    'normtail',{z},erfc(abs(z)./sqrt(2));
    'ols',{X,x},X\x;
    'pinv',{a},pinv(a);
    'power',{complexX},abs(complexX).^2;
    'prob',{x},x./sum(x);
    'quantile',{x,.25},1.75;
    'rank',{a},rank(a);
    'rms',{complexX},sqrt(mean(abs(complexX).^2));
    'softmax',{z},exp(z)./sum(exp(z));
    'solve',{a,[1;2]},a\[1;2];
    'sqrt',{x},sqrt(x);
    'std',{x},std(x);
    'sum',{x},sum(x);
    'unit',{complexX},complexX./sqrt(sum(abs(complexX).^2));
    'var',{x},var(x);
    'whiten',{a},wh;
    'zscore',{x},(x-mean(x))/std(x)};
for k=1:size(cases,1)
    fun=str2func(['hnf_rob' cases{k,1}]); args=cases{k,2};
    ordinary=fun(args{:},'arithmetic','standard');
    close_enough(ordinary,cases{k,3});
    assert(isequaln(fun(args{:}),ordinary));
    close_enough(fun(args{:},'arithmetic','robust'),cases{k,3});
end
% Eigenvectors are sign-indeterminate. Check the reconstructed covariance.
for flag=[false true]
    [V,D,info]=hnf_robeig(a,'arithmetic',hnf_arithmetic_name(flag));
    close_enough(V*diag(D)*V',a); assert(isstruct(info));
    [state,mu,sd]=hnf_robmoments(X,'arithmetic',hnf_arithmetic_name(flag));
    close_enough(mu,mean(X)); close_enough(sd,std(X)); assert(isequal(state.count,[4 4]));
end
% Several operations coincide on ordinary inputs. Diagnose actual numerical
% mode selection where their native intermediate cannot represent the value.
R=realmax;
standard = {'arithmetic','standard'};
robust = {'arithmetic','robust'};
assert(isinf(hnf_robdiv(1,0)) && hnf_robdiv(1,0,robust{:})==0);
assert(isinf(hnf_roblogsumexp([1000,1000])));
close_enough(hnf_roblogsumexp([1000,1000],robust{:}),1000+log(2));
assert(all(isnan(hnf_robsoftmax([1000,1000]))));
assert(all(hnf_robsoftmax([1000,1000],robust{:})==.5));
assert(isinf(hnf_robrms([R R],2,'includenan')));
assert(hnf_robrms([R R],2,'includenan',robust{:})==R);
assert(hnf_robnorm([1e-200 0],2)==0);
assert(hnf_robnorm([1e-200 0],2,robust{:})>0);
assert(isinf(hnf_robpower(R,struct('output','log'))));
assert(isfinite(hnf_robpower(R,struct('output','log'),robust{:})));
assert(isinf(hnf_roblogdet(diag([1e300,1e300]))));
assert(isfinite(hnf_roblogdet(diag([1e300,1e300]),robust{:})));
% Check the two remaining primitives' metadata as well as their values.
[v0,d0,i0]=hnf_robeig(a); [v1,d1,i1]=hnf_robeig(a,standard{:});
assert(isequaln(v0,v1) && isequaln(d0,d1) && isequaln(i0,i1));
[s0,m0,z0]=hnf_robmoments(X); [s1,m1,z1]=hnf_robmoments(X,standard{:});
assert(isequaln(s0,s1) && isequaln(m0,m1) && isequaln(z0,z1));
assert(isequaln(hnf_robdiv([Inf NaN],2,'arithmetic','standard'),[Inf NaN]));
% Explicit policies still apply on either numerical path. Check omission,
% native complex-domain behavior, weighted OLS, regularization and metadata.
close_enough(hnf_robmean([1 NaN Inf],2,struct('nonfinite','omit'),'arithmetic','standard'),1);
close_enough(hnf_robstd([1 NaN 3],1,2,'omitnan','arithmetic','standard'),1);
close_enough(hnf_robsqrt(-1,'arithmetic','standard'),sqrt(-1));
assert(hnf_robdiv(1,0,struct('denominatorPolicy','floor','denominatorFloor',.5),'arithmetic','standard')==2);
[coef,~,~,info]=hnf_robols(X,x,struct('weights',[1;1;2;0]),'arithmetic','standard');
ww=sqrt([1;1;2;0]); close_enough(coef,(ww.*X)\(ww.*x)); assert(isstruct(info));
[detval,signval]=hnf_roblogdet(-a,'arithmetic','standard');
close_enough(detval,log(abs(det(-a)))); assert(signval==sign(det(-a)));
[~,d]=hnf_robeig(a,struct('order','descend'),'arithmetic','standard');
close_enough(d,sort(eig(a),'descend'));
% Standard MATLAB Cholesky uses the selected triangle; robust symmetrization
% of an input matrix belongs exclusively to the robust path.
tri=[4 99;1 3];
[L,~,used]=hnf_robchol(tri,'arithmetic','standard');
close_enough(L,chol(tri,'lower')); close_enough(used,[4 1;1 3]);
ill=diag([1.5 2*eps]);
close_enough(hnf_robpinv(ill,'arithmetic','standard'),pinv(ill));
assert(~hnf_arithmetic_enabled());
end

function close_enough(actual,expected)
assert(isequal(size(actual),size(expected)) && ...
    all(abs(actual(:)-expected(:))<=1e-10.*max(1,abs(expected(:)))));
end
