function out = nf_collision_content(action,first,second)
% Compare complete file trees, including hidden/data files and empty folders.
% Never follow links or read special files. The fast shape comparison runs
% before a byte comparison. Restoration uses a separately recorded SHA-256.
%
% Preserve relative paths and entry kinds in tree comparisons. Missing, unreadable or
% linked content prevents an exact-equivalence claim.
if nargin<3, second=''; end
out=false;
if strcmp(action,'compare')
    % For two differently packaged releases, report which corresponding
    % files actually agree. Relative paths keep each version's layout.
    a=listing(first); b=listing(second);
    out=struct('equivalence','unverified','exactFiles',{{}},'differentEntries',{{}}, ...
        'onlyEmbedded',{{}},'onlySelected',{{}});
    if isempty(a) || isempty(b), return; end
    [names,ai,bi]=intersect(a(:,1),b(:,1));
    out.onlyEmbedded=setdiff(a(:,1),b(:,1)); out.onlySelected=setdiff(b(:,1),a(:,1));
    for k=1:numel(names)
        left=ai(k); right=bi(k); n=names{k};
        if ~isequal(a(left,2:3),b(right,2:3))
            out.differentEntries{end+1}=n;
        elseif a{left,2}
            if equal_files(join_path(first,n),join_path(second,n))
                out.exactFiles{end+1}=n;
            else
                out.differentEntries{end+1}=n;
            end
        end
    end
    if isempty(out.differentEntries) && isempty(out.onlyEmbedded) && isempty(out.onlySelected)
        out.equivalence='identical';
    else
        out.equivalence='different';
    end
elseif strcmp(action,'equal')
    a=listing(first); b=listing(second);
    if isempty(a) || ~isequal(a,b), return; end
    for i=1:size(a,1)
        if a{i,2} && ~equal_files(join_path(first,a{i,1}),join_path(second,a{i,1})), return; end
    end
    out=true;
elseif strcmp(action,'digest')
    out=''; a=listing(first); if isempty(a), return; end
    md=javaMethod('getInstance','java.security.MessageDigest','SHA-256');
    for i=1:size(a,1)
        name=unicode2native(a{i,1},'UTF-8');
        md.update(int8(sprintf('%d %d %0.0f ',numel(name),a{i,2},a{i,3})));
        if ~isempty(name), md.update(typecast(uint8(name),'int8')); end
        if a{i,2}
            [fid,msg]=fopen(join_path(first,a{i,1}),'rb');
            if fid<0, error('NeuroFreq:CollisionRead','%s',msg); end
            guard=onCleanup(@() fclose(fid));
            while ~feof(fid)
                bytes=fread(fid,262144,'*uint8');
                if ~isempty(bytes), md.update(typecast(bytes,'int8')); end
            end
            [~,err]=ferror(fid); if err, error('NeuroFreq:CollisionRead','File read failed.'); end
            clear guard
        end
    end
    out=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
else
    error('NeuroFreq:CollisionAction','Unknown content operation.');
end
end

function yes=equal_files(first,second)
% Read equal-sized binary chunks from both paths until bytes differ or both reads
% reach EOF without an I/O error.
yes=false; a=fopen(first,'rb'); if a<0, return; end
ga=onCleanup(@() fclose(a)); %#ok<NASGU>
b=fopen(second,'rb'); if b<0, return; end
gb=onCleanup(@() fclose(b)); %#ok<NASGU>
while true
    left=fread(a,262144,'*uint8'); right=fread(b,262144,'*uint8');
    if ~isequal(left,right), return; end
    if isempty(left), break; end
end
[~,ea]=ferror(a); [~,eb]=ferror(b); yes=ea==0 && eb==0;
end

function rows=listing(root)
% Build a relative tree inventory including directories and files. A link or
% unreadable entry prevents a conclusive tree comparison.
rows=cell(0,3); todo={''};
while ~isempty(todo)
    rel=todo{end}; todo(end)=[];
    f=javaObject('java.io.File',join_path(root,rel));
    if javaMethod('isSymbolicLink','java.nio.file.Files',f.toPath())
        rows=cell(0,3); return
    elseif f.isDirectory()
        if ~f.canRead(), rows=cell(0,3); return; end
        names=f.listFiles();
        if isempty(names)
            % File.listFiles() can also return null for an unreadable directory.
            % NIO's directory stream throws on an enumeration error.
            j=javaMethod('newDirectoryStream','java.nio.file.Files',f.toPath()); j.close();
        end
        child=cell(numel(names),1);
        for k=1:numel(names), child{k}=char(names(k).getName()); end
        child=sort(child);
        for k=numel(child):-1:1
            if isempty(rel), value=child{k}; else, value=[rel '/' child{k}]; end
            todo{end+1}=value; %#ok<AGROW>
        end
        rows(end+1,:)={rel,false,0}; %#ok<AGROW>
    elseif f.isFile()
        rows(end+1,:)={rel,true,double(f.length())}; %#ok<AGROW>
    else
        rows=cell(0,3); return
    end
end
end

function p=join_path(root,rel)
% Convert a portable relative inventory key to the host separator beneath the root.
% The empty key denotes the root itself.
if isempty(rel), p=root; else, p=fullfile(root,strrep(rel,'/',filesep)); end
end
