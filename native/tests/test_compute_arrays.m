function n = test_compute_arrays(worker, device, hasFP64)
% TEST_COMPUTE_ARRAYS  Compare a selected worker device to the host runtime.
%   N = TEST_COMPUTE_ARRAYS(WORKER, DEVICE, HASFP64) runs file-ABI and array
%   tests on exactly DEVICE, the stable ID printed by WORKER probe. Supply
%   absolute paths for WORKER. HASFP64 describes arithmetic capability (byte
%   permutation always covers complex double records). This developer test
%   uses MATLAB/Octave's PERMUTE and MTIMES as independent references.
%   It creates a fresh temporary directory and removes it even on failure.
%   Passing these cases does not establish equality for arbitrary GEMMs.
if nargin<3, hasFP64=false; end
tmp=tempname;
[ok,msg]=mkdir(tmp); assert(ok,msg);
guard=onCleanup(@() rmdir(tmp,'s')); %#ok<NASGU>
a=fullfile(tmp,'input A.bin'); b=fullfile(tmp,'input B.bin');
out=fullfile(tmp,'output.bin');
n=0;

% Byte axis 1 stays fixed. The remaining dimensions use MATLAB's one-based
% PERMUTE contract. Include singleton, trailing and maximum supported ranks.
shapes={13, [7 5], [3 4 7], [3 1 5 2], [2 3 1 4 2], [2 ones(1,14) 3]};
orders={1, [2 1], [3 1 2], [2 4 1 3], [5 3 4 1 2], 16:-1:1};
for width=[1 2 4 8 16]
    for i=1:numel(shapes)
        dims=shapes{i}; order=orders{i};
        bytes=uint8(mod((0:(width*prod(dims)-1))*137+29,256));
        % FP32/64 payloads, infinities, signed zero and arbitrary paired
        % real/imaginary words must survive even on devices without FP64.
        pattern=uint8([0 0 0 128 0 0 128 127 1 0 192 127 0 0 0 0 ...
                       19 0 0 0 0 0 248 127 1 0 0 0 0 0 0 0]);
        q=min(numel(bytes),numel(pattern)); bytes(1:q)=pattern(1:q);
        writefile(a,bytes,'uint8');
        req={'permute',num2str(width),csv(dims),csv(order),a,out};
        invoke(worker,device,req,true);
        x=reshape(bytes,[width dims]);
        expected=permute(x,[1 order+1]);
        assert(isequal(readfile(out,'uint8'),expected(:)));
        delete(out); n=n+1;
    end
end

% Rectangular dimensions cross local tile sizes in each direction. Dyadic
% test values keep the products and sums exactly representable in both types.
precisions={'single'}; if hasFP64, precisions{end+1}='double'; end
for i=1:numel(precisions)
    prec=precisions{i};
    for s={[11 13 7],[9 5 19],[1 1 1],[2 3 1],[4 1 17]}
        sizes=s{1}; m=sizes(1); cols=sizes(2); k=sizes(3);
        A=reshape(cast((mod((1:m*k)*13,27)-12)/16,prec),[m k]);
        B=reshape(cast((mod((1:k*cols)*17,31)-15)/16,prec),[k cols]);
        writefile(a,A,prec); writefile(b,B,prec);
        req={'gemm',prec,num2str(m),num2str(cols),num2str(k),a,b,out};
        invoke(worker,device,req,true); expected=A*B;
        assert(isequal(readfile(out,prec),expected(:)));
        delete(out); n=n+1;
    end
end

% Input schema, rank, product overflow, truncated/oversized files, unsupported
% precision, and duplicate/existing/aliased outputs are all observable on disk.
writefile(a,uint8([1 2 3 4]),'uint8');
bad={{'permute','3','2','1',a,out}, {'permute','1','0','1',a,out}, ...
    {'permute','1','3,1','1,1',a,out}, {'permute','1','2,1','1',a,out}, ...
    {'permute','1','2,','1,2',a,out}, {'permute','1','1,2','3,1',a,out}, ...
    {'permute','1','4294967295,4294967295','1,2',a,out}, ...
    {'permute','1',csv(ones(1,17)),csv(1:17),a,out}, ...
    {'permute','1','5','1',a,out}, {'permute','1','3','1',a,out}, ...
    {'permute','1','4','1',[a ' absent'],out}, ...
    {'gemm','half','1','1','1',a,b,out}};
for i=1:numel(bad)
    invoke(worker,device,bad{i},false); assert(~exist(out,'file')); n=n+1;
end
writefile(out,uint8([137 218]),'uint8');
invoke(worker,device,{'permute','1','4','1',a,out},false);
assert(isequal(readfile(out,'uint8'),uint8([137;218]))); n=n+1;
invoke(worker,device,{'permute','1','4','1',a,a},false);
assert(isequal(readfile(a,'uint8'),uint8([1;2;3;4]))); n=n+1;
fprintf('%d native array and file-ABI checks passed on %s.\n',n,device);
end

function s=csv(v)
% Encode a positive integer axis or extent vector for the CLI.
s=sprintf('%d,',v); s(end)=[];
end
function writefile(path,x,prec)
% Serialize column-major host values at their declared native precision.
f=fopen(path,'wb'); assert(f>=0);
g=onCleanup(@() fclose(f)); %#ok<NASGU>
assert(fwrite(f,x,prec)==numel(x));
end
function x=readfile(path,prec)
% Read the completed result as one native-precision column for comparison.
f=fopen(path,'rb'); assert(f>=0);
g=onCleanup(@() fclose(f)); %#ok<NASGU>
x=fread(f,Inf,['*' prec]);
end
function invoke(worker,device,args,success)
% Check both process outcome and JSON receipt, including the executed device.
args=[{worker,'execute','--device',device} args];
cmd=cellfun(@shellarg,args,'UniformOutput',false);
[status,body]=system(strjoin(cmd,' '));
reply=jsondecode(body);
if success
    assert(status==0 && strcmp(reply.status,'ok'),body);
    assert(strcmp(reply.devices(1).id,device));
else
    assert(status~=0 && any(strcmp(reply.status,{'error','restricted'})),body);
end
end
function s=shellarg(s)
% Pass fixture paths through the shell as distinct arguments on each platform.
if ispc
    assert(isempty(regexp(s,'["%&|^!<>]','once')),'Unsupported test path');
    s=['"' s '"'];
else
    q=char(39);
    s=[q strrep(s,q,[q char(34) q char(34) q]) q];
end
end
