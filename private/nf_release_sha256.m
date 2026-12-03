function digest = nf_release_sha256(file)
% SHA-256 of the file's exact bytes, including original newlines. The largest
% file in the published release bounds the buffer in the Octave hash path.
%
% Return a lowercase hexadecimal digest or report the file that failed to open or
% read.
fid = fopen(file,'rb');
if fid<0, error('NeuroFreq:IntegrityRead','Could not open %s.',file); end
done = onCleanup(@() fclose(fid)); %#ok<NASGU>
if exist('OCTAVE_VERSION','builtin')
    digest = hash('sha256',char(fread(fid,Inf,'*uint8').'));
else
    md = javaMethod('getInstance','java.security.MessageDigest','SHA-256');
    while ~feof(fid)
        bytes = fread(fid,1024*1024,'*uint8');
        if ~isempty(bytes), md.update(typecast(bytes,'int8')); end
    end
    digest = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
[msg,code] = ferror(fid);
if code~=0, error('NeuroFreq:IntegrityRead','Cannot read %s. %s',file,msg); end
end
