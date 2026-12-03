function yes = nf_release_link(file)
% Check the entry itself, including a dangling link, before opening it.
%
% Read filesystem metadata with the runtime's available interface so a traversal can
% report links separately from ordinary files.
if exist('OCTAVE_VERSION','builtin')
    [s,err]=lstat(file);
    yes = err==0 && S_ISLNK(s.mode);
else
    f=javaObject('java.io.File',file);
    yes=javaMethod('isSymbolicLink','java.nio.file.Files',f.toPath());
    if ispc && ~yes && f.exists()
        yes=~strcmpi(char(f.getAbsolutePath()),char(f.getCanonicalPath()));
    end
end
end
