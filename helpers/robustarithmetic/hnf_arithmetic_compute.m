function [y,p] = hnf_arithmetic_compute(op,varargin)
% HNF_ARITHMETIC_COMPUTE  Execute a primitive within a robust or standard routine.
%   y = hnf_arithmetic_compute('mtimes',A,B) applies the active GEMM policy.
%   'permute' and 'ipermute' take the same arguments as the host functions.
%   [L,p] = hnf_arithmetic_compute('chol',A,'lower') preserves the native
%   positive-definiteness flag used to decide whether to repair or reject A.
%   A single-output chol preserves the interpreter's failure behavior.
%   X = hnf_arithmetic_compute('trsm',T,B,'lower'|'upper') solves T*X=B
%   for the selected triangle. The host call requests two linsolve outputs
%   as in the original routines, which discard the condition estimate.
%   A standalone installation of the arithmetic folder uses host operations.
if exist('nf_compute','file') == 2
    if nargout>1 && strcmp(op,'chol')
        [y,~,p] = nf_compute(op,varargin{:});
    else
        y = nf_compute(op,varargin{:});
    end
    return
end
switch op
    case 'mtimes', y = varargin{1}*varargin{2};
    case 'permute', y = permute(varargin{:});
    case 'ipermute', y = ipermute(varargin{:});
    case 'chol'
        if nargout>1, [y,p] = chol(varargin{:});
        else, y = chol(varargin{:}); end
    case 'trsm'
        switch varargin{3}
            case 'lower', triangle=struct('LT',true);
            case 'upper', triangle=struct('UT',true);
            otherwise, error('NeuroFreq:ComputeOperation','Expected lower or upper for trsm.');
        end
        [y,~] = linsolve(varargin{1},varargin{2},triangle);
    otherwise
        error('NeuroFreq:ComputeOperation','Unknown arithmetic operation %s.',op);
end
end
