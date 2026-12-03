function [rows,notes]=nf_compute_calibrate_operations(g,gateway,policy,progress,probeSeconds,hostFree,refresh)
% NF_COMPUTE_CALIBRATE_OPERATIONS  Time complete FFT, convolution and solver calls.
% Each record measures a specific layout and floating-point precision against
% the host algorithm with matched arguments. Shape tables extend the bounded
% defaults. No fixture changes the interpreter's random-number stream.
rows=struct([]); notes={}; if ~g.usable || nf_compute_device_matches(g,policy.disabledDevices), return; end
% Transform dimensions are [requestedLength batchCount inputStride inputLength].
% A stride is the product of dimensions preceding the transform axis.
fftShapes=[64 1 1 64;256 8 1 256;512 1 1 512;1000 8 1 1000;1024 32 1 1024;256 8 8 256;256 4 1 192];
tables={fftShapes,[32 48 1 32 48;64 64 4 64 64],[64 7;256 32;2048 129],[8;32;256],[8 1;32 8;128 32],[32 16;32 32;16 32;128 64],[32 32 32;64 16 32;128 128 128;256 256 256;64 512 64]};
fields={'extraFftShapes','extraFft2Shapes','extraConvShapes','extraCholSizes','extraTrsmShapes','extraSvdShapes','extraGemmShapes'};
ops={{'fft','ifft','hilbert'},{'fft2','ifft2'},{'conv'},{'chol'},{'trsm'},{'svdvals'},{'mtimes'}};
for f=1:numel(fields)
    extra=nf_resource_value(policy,fields{f},[]);
    table=tables{f};
    for j=1:size(extra,1)
        if ~ismember(extra(j,:),table,'rows'), table(end+1,:)=extra(j,:); end %#ok<AGROW>
    end
    for i=1:size(table,1)
        s=table(i,:); board=g; available=hostFree;
        for cmd=ops{f}
            op=cmd{1}; required={op};
            if strcmp(op,'hilbert') && (s(3)~=1 || ~(exist('hilbert','file') || exist('hilbert','builtin'))), continue; end
            if strcmp(op,'mtimes'), required={'cgemm'}; elseif strcmp(op,'fft2'), required={'fft'}; elseif strcmp(op,'ifft2'), required={'ifft'};
            elseif any(strcmp(op,{'conv','hilbert'})), required={'fft','ifft'}; end
            if ~all(ismember(required,g.executionOps)), continue; end
            if i>size(tables{f},1) && ~isempty(refresh)
                [live,allDevices]=refresh(); match=find(strcmp({allDevices.id},g.id));
                if numel(match)~=1 || ~nf_compute_same_gpu(struct('providers',g),allDevices(match)), continue; end
                board=allDevices(match); available=live.memory.availableBytes;
            end
            for kind={'single','double'}
                t=kind{1}; if strcmp(t,'double') && ~(g.fp64Known && g.fp64), continue; end
                % Include host signal generation, packed inputs, output, nested
                % FFT intermediates and the double reference residual at peak.
                switch f
                    case 1, count=s(2)*max(s(1),s(4));
                    case 2, count=max(s(1),s(4))*max(s(2),s(5))*s(3);
                    case 3, count=2^nextpow2(sum(s)-1);
                    case 4, count=s(1)^2;
                    case 5, count=max(s(1)^2,prod(s));
                    case 6, count=prod(s);
                    case 7, count=s(1)*s(2)+s(1)*s(3)+s(2)*s(3);
                end
                if ~isfinite(available) || 256*count>available*policy.memoryFraction, continue; end
                variants={'real','complex'};
                if strcmp(op,'hilbert'), variants={'real'}; elseif f==3, variants={'real/real','complex/real','real/complex','complex/complex'};
                elseif f==7, variants={'complex/complex','real/complex','complex/real'};
                elseif f==6, variants={'values'}; elseif f>=4, variants={'upper','lower'}; end
                for v=variants
                    args=fixture(f,s,t,v{1}); modes={''};
                    if strcmp(op,'hilbert'), args=args(1:2); end
                    if f==3, modes={'full','same','valid'}; end
                    for mode=modes
                        if f==3, args{3}=mode{1}; end
                        [row,note]=nf_compute_measure_case(board,gateway,policy,progress,probeSeconds,available,op,args);
                        if ~isempty(row), rows=[rows row]; end %#ok<AGROW>
                        if ~isempty(note), notes{end+1}=note; end %#ok<AGROW>
                    end
                end
            end
        end
    end
end
if any(strcmp(g.executionOps,'permute'))
    [pr,pn]=nf_compute_permute_calibrate(g,gateway,policy,progress,probeSeconds,hostFree,refresh);
    rows=[rows pr]; notes=[notes pn(:).'];
end
end

function args=fixture(f,s,t,variant)
% Build noninteger deterministic test data. Asymmetric complex values expose
% forward/inverse sign, phase, column boundaries and conjugation mistakes.
switch f
    case 1
        if s(3)==1, shape=[s(4) s(2)]; dim=1;
        else, shape=[s(3) s(4) s(2)/s(3)]; dim=2; end
        args={signal(shape,t,variant,1),s(1),dim};
    case 2
        args={signal([s(4:5) s(3)],t,variant,1),s(1),s(2)};
    case 3
        kinds=strsplit(variant,'/');
        args={signal([s(1) 1],t,kinds{1},1),signal([s(2) 1],t,kinds{2},2)};
    case 7
        kinds=strsplit(variant,'/');
        args={signal(s([1 3]),t,kinds{1},1),signal(s([3 2]),t,kinds{2},3)};
    case 6
        % A diagonally dominant square block supplies full rank even though
        % trigonometric samples on a regular grid can have small matrix rank.
        a=signal(s,t,'real',1)/cast(4*max(s),t);
        ix=1+(0:min(s)-1)*(s(1)+1);
        a(ix)=a(ix)+cast(1+(1:min(s))/min(s),t); args={a};
    otherwise
        n=s(1); a=signal([n n],t,'real',1)/cast(4*n,t);
        if f==4
            % The active triangle describes an SPD matrix by strict diagonal
            % dominance. The other triangle deliberately disagrees.
            a(1:n+1:end)=1+abs(a(1:n+1:end)); args={a,variant};
        else
            a(1:n+1:end)=1+abs(a(1:n+1:end));
            args={a,signal(s,t,'real',2),variant};
        end
end
end

function x=signal(shape,t,kind,offset)
% Bounded trigonometric samples avoid RNG side effects and binary-only data.
i=(1:prod(shape))+offset;
x=cast(reshape(sin(i*.317)+.29*cos(i*.227),shape),t);
if strcmp(kind,'complex'), x=complex(x,cast(reshape(cos(i*.781)-.32*sin(i*.457),shape),t)); end
end
