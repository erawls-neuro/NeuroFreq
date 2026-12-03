function test_nf_standard_ridge()
% TEST_NF_STANDARD_RIDGE  Verify the augmented system in original units.
%   Use real and complex dense designs in both supported precisions. This
%   exercises standard-mode OLS ridge directly, including on Octave where
%   the MATLAB EYE(...,'like',A) signature is unavailable.
for cls = {'single','double'}
    A = cast([2 -1;1 4;3 2;0 -4],cls{1});
    Y = cast([1 3;4 -1;0 2;2 5],cls{1});
    for complexInput = [false,true]
        if complexInput, A = A + 1i*flipud(A); end
        ridge = .03;
        scale = max(max(abs(real(A(:)))),max(abs(imag(A(:)))));
        test = hnf_robols(A,Y,struct('ridge',ridge),'arithmetic','standard');
        reference = [A;sqrt(ridge)*scale*eye(2,cls{1})] \ [Y;zeros(2,2,cls{1})];
        assert(strcmp(class(test),cls{1}));
        assert(norm(test-reference,'fro') < 32*eps(cls{1})*max(1,norm(reference,'fro')));
    end
end
end
