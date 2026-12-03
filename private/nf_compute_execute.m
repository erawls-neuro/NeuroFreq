function out=nf_compute_execute(worker,id,j,a,b)
% NF_COMPUTE_EXECUTE  Exchange raw column-major arrays with one external worker.
% All files belong to a fresh private staging directory. Full-width signed
% zeros and NaN payloads move as raw native bytes, and complex elements are
% stored as adjacent real/imaginary scalars. No values are downcast to FP32.
stage=tempname;
[ok,msg]=mkdir(stage);
if ~ok || ~isempty(msg), error('NeuroFreq:ComputeIO','Could not create private staging directory. %s',msg); end
cleanup=onCleanup(@() rmdir(stage,'s')); %#ok<NASGU>
if ~ispc
    % Cluster temp directories can be world-searchable. Set permissions before
    % creating any scientific data inside the newly claimed directory.
    [status,~]=nf_resource_command({'chmod','700',stage},5,1024);
    if status~=0, error('NeuroFreq:ComputeIO','Cannot protect compute staging directory.'); end
end
aFile=fullfile(stage,'a.bin'); output=fullfile(stage,'result.bin');
write_array(aFile,a,j);
if strcmp(j.operation,'permute')
    args={'permute',sprintf('%d',j.width),vector(j.dims),vector(j.order),aFile,output};
else
    bFile=fullfile(stage,'b.bin'); write_array(bFile,b,j);
    args={'gemm',j.precision,vector(j.dims(1)),vector(j.dims(2)),vector(j.dims(3)),aFile,bFile,output};
end
% Driver JIT caches can exceed the output of small numerical fixtures.
[status,report]=nf_resource_command([{worker,'execute','--device',id} args],120,65536,max(32*2^20,j.outputBytes));
if status~=0, error('NeuroFreq:ComputeWorker','External compute worker exited with status %d.',status); end
result=jsondecode(report);
if ~isscalar(result) || ~all(isfield(result,{'status','devices','schemaVersion'})) || ...
        ~isequal(result.schemaVersion,1) || ~strcmp(result.status,'ok') || ...
        ~isstruct(result.devices) || ~isscalar(result.devices) || ...
        ~isfield(result.devices,'id') || ~strcmp(id,result.devices.id)
    error('NeuroFreq:ComputeWorker','External compute worker did not complete the requested operation.');
end
d=dir(output);
if ~isscalar(d) || d.isdir || d.bytes~=j.outputBytes
    error('NeuroFreq:ComputeIO','Wrong output size from worker. Expected %.0f bytes.',j.outputBytes);
end
out=read_array(output,j);
end

function out=read_array(output,j)
% Close the output handle before the outer scope removes the staging folder,
% including on Windows filesystems where open files cannot be unlinked.
fid=fopen(output,'rb'); if fid<0, error('NeuroFreq:ComputeIO','Cannot open worker output.'); end
closeOut=onCleanup(@() fclose(fid)); %#ok<NASGU>
elements=prod(j.shape);
if j.complex
    % Chunked deinterleaving bounds host scratch independently of matrix size.
    out=complex(zeros(j.shape,j.precision));
    step=min(elements,2^16);
    for start=1:step:elements
        last=min(start+step-1,elements); count=last-start+1;
        [raw,n]=fread(fid,[2,count],['*' j.precision]);
        if n~=2*count, error('NeuroFreq:ComputeIO','Truncated complex result.'); end
        out(start:last)=complex(raw(1,:),raw(2,:));
    end
else
    [values,n]=fread(fid,elements,['*' j.precision]);
    if n~=elements, error('NeuroFreq:ComputeIO','Truncated real result.'); end
    out=reshape(values,j.shape);
end
end

function s=vector(numbers)
% Decimal CLI arguments describe dimensions and 1-based MATLAB axis order.
s=sprintf('%.0f,',numbers); s(end)=[];
end

function write_array(file,x,j)
% Write a fresh, local, native-endian array consumed by the same host binary.
fid=fopen(file,'wb'); if fid<0, error('NeuroFreq:ComputeIO','Cannot create input file.'); end
try
    if j.complex
        count=numel(x); step=2^16;
        for first=1:step:count
            last=min(first+step-1,count); piece=x(first:last);
            pairs=[reshape(real(piece),1,[]);reshape(imag(piece),1,[])];
            if fwrite(fid,pairs,j.precision)~=numel(pairs), error('NeuroFreq:ComputeIO','Short complex input write.'); end
        end
    else
        if fwrite(fid,x,j.precision)~=numel(x), error('NeuroFreq:ComputeIO','Short real input write.'); end
    end
catch problem
    fclose(fid); rethrow(problem);
end
if fclose(fid)~=0, error('NeuroFreq:ComputeIO','Could not flush worker input.'); end
end
