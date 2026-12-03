function result=nf_collision_journal(action,root,value)
% Write-ahead journal. Java's file lock is released by process exit. Each
% rename stays on one filesystem; status publication uses an atomic rename.
%
% Quarantined entries retain their relative paths under the transaction directory. The
% journal records progress so a later restore can distinguish staged and original
% entries.
base=fullfile(root,'dependencies','redundant');
if ~strcmp(nf_canonical(base),base), error('NeuroFreq:CollisionPath','Linked quarantine.'); end
if ~isfolder(base)
    if strcmp(action,'recover'), result=[]; return; end
    [ok,msg]=mkdir(base); if ~ok, error('NeuroFreq:CollisionPath','%s',msg); end
end
lockFile=fullfile(base,'quarantine.lock'); checked_path(lockFile);
file=javaObject('java.io.RandomAccessFile',lockFile,'rw');
locked=onCleanup(@() file.close()); %#ok<NASGU>
lock=file.getChannel().tryLock();
if isempty(lock), error('NeuroFreq:CollisionBusy','Another process is changing %s.',base); end
switch action
    case 'recover'
        runs=dir(fullfile(base,'tx-*'));
        for i=1:numel(runs)
            if runs(i).isdir
                folder=fullfile(base,runs(i).name);
                checked_path(folder);
                jf=fullfile(folder,'journal.mat');
                if ~isfile(jf), continue; end
                j=read_journal(folder);
                if any(strcmp(j.state,{'moving','restoring'})), restore(root,folder,j); end
            end
        end
        result=[];
    case 'restore'
        if ~ischar(value) || isempty(regexp(value,'^tx-[a-zA-Z0-9_-]+$','once'))
            error('NeuroFreq:CollisionID','Invalid transaction identifier.');
        end
        folder=fullfile(base,value); checked_path(folder);
        result=restore(root,folder,read_journal(folder));
    case 'apply'
        [~,tag]=fileparts(tempname(base)); token=['tx-' tag]; folder=fullfile(base,token);
        [ok,msg]=mkdir(folder); if ~ok || ~isempty(msg), error('NeuroFreq:CollisionPath','Cannot claim a fresh quarantine directory.'); end
        moves=struct('source',{},'reference',{},'sha256',{});
        for i=1:numel(value)
            a=value(i).source; b=value(i).reference;
            if ~nf_collision_owned(root,a) || ~nf_collision_content('equal',a,b)
                error('NeuroFreq:CollisionChanged','Collision candidate changed before quarantine: %s',a);
            end
            moves(end+1)=struct('source',a(numel(root)+2:end),'reference',b, ...
                'sha256',nf_collision_content('digest',a)); %#ok<AGROW>
        end
        j=struct('version',1,'token',token,'state','moving','moves',moves);
        publish(folder,j);
        try
            for i=1:numel(moves)
                [src,dst]=locations(root,folder,j,i);
                parent=fileparts(dst);
                if ~isfolder(parent), [ok,msg]=mkdir(parent); if ~ok, error('NeuroFreq:CollisionPath','%s',msg); end, end
                move_new(src,dst);
                if ~strcmp(nf_collision_content('digest',dst),moves(i).sha256)
                    error('NeuroFreq:CollisionChanged','Source changed while moving %s.',src);
                end
            end
            j.state='applied'; publish(folder,j); result=token;
        catch err
            restore(root,folder,read_journal(folder)); rethrow(err)
        end
    otherwise
        error('NeuroFreq:CollisionAction','Unknown journal action.');
end
end

function j=restore(root,folder,j)
% Replay the recorded moves in reverse, checking original and quarantined locations
% before restoring. Publish the final state only after all entries are accounted for.
if strcmp(j.state,'restored'), return; end
if ~any(strcmp(j.state,{'moving','restoring','applied'})), error('NeuroFreq:CollisionJournal','Unknown transaction state.'); end
% Preflight every source before moving anything back. Preserve a replacement
% installed or edited after quarantine, even if it shares the same name.
for i=numel(j.moves):-1:1
    [src,dst]=locations(root,folder,j,i);
    if exists_here(dst)
        if exists_here(src), error('NeuroFreq:CollisionOccupied','Restore would overwrite %s.',src); end
        if ~strcmp(nf_collision_content('digest',dst),j.moves(i).sha256)
            error('NeuroFreq:CollisionChanged','Preserved item changed: %s.',dst);
        end
    elseif ~exists_here(src) || strcmp(j.state,'applied')
        error('NeuroFreq:CollisionMissing','Preserved item is missing: %s.',dst);
    end
end
j.state='restoring'; publish(folder,j);
for i=numel(j.moves):-1:1
    [src,dst]=locations(root,folder,j,i); if ~exists_here(dst), continue; end
    p=fileparts(src); if ~isfolder(p), [ok,msg]=mkdir(p); if ~ok, error('NeuroFreq:CollisionPath','%s',msg); end, end
    move_new(dst,src);
end
j.state='restored'; publish(folder,j);
end

function [src,dst]=locations(root,folder,j,i)
% Derive the two locations from a journal key and verify both belong to the permitted
% install and transaction trees.
rel=j.moves(i).source; src=fullfile(root,rel); dst=fullfile(folder,'files',rel);
if ~nf_collision_owned(root,src) || ~nf_under(dst,fullfile(folder,'files'))
    error('NeuroFreq:CollisionJournal','Invalid quarantine path.');
end
checked_path(src); checked_path(dst);
end

function j=read_journal(folder)
% Load only the transaction receipt and validate its schema and tag against the folder
% that contains it.
f=fullfile(folder,'journal.mat'); checked_path(f);
data=load(f,'j'); [~,tag]=fileparts(folder);
if ~isfield(data,'j') || ~isstruct(data.j) || ~isscalar(data.j) || ...
        ~all(isfield(data.j,{'version','token','state','moves'})) || ...
        ~isequal(data.j.version,1) || ~strcmp(data.j.token,tag)
    error('NeuroFreq:CollisionJournal','Could not verify the quarantine receipt in %s.',folder);
end
j=data.j;
end

function publish(folder,j)
% Write the updated journal to a temporary MAT-file in the same directory and
% atomically replace the previous receipt.
path=[tempname(folder) '.mat']; c=onCleanup(@() clean_stage(path)); %#ok<NASGU>
save(path,'j','-v7');
f=javaObject('java.io.File',path); g=javaObject('java.io.File',fullfile(folder,'journal.mat'));
o=javaArray('java.nio.file.CopyOption',2);
o(1)=javaMethod('valueOf','java.nio.file.StandardCopyOption','ATOMIC_MOVE');
o(2)=javaMethod('valueOf','java.nio.file.StandardCopyOption','REPLACE_EXISTING');
javaMethod('move','java.nio.file.Files',f.toPath(),g.toPath(),o);
end
function clean_stage(p)
% Delete an unpromoted temporary journal after a failed save or rename.
if isfile(p), delete(p); end
end
function checked_path(p)
% Require a canonical path and inspect its ancestors before using a journal location.
if ~strcmp(nf_canonical(p),p), error('NeuroFreq:CollisionPath','Linked or noncanonical path %s.',p); end
f=javaObject('java.io.File',p);
if javaMethod('isSymbolicLink','java.nio.file.Files',f.toPath()), error('NeuroFreq:CollisionPath','Linked %s.',p); end
end
function yes=exists_here(p)
% Treat both files and directories as occupying a move destination.
yes=isfile(p)||isfolder(p);
end
function move_new(src,dst)
% Atomically move one journal entry after checking both paths and refusing a
% preexisting destination.
if exists_here(dst), error('NeuroFreq:CollisionOccupied','Destination already exists: %s',dst); end
checked_path(src); checked_path(dst);
f=javaObject('java.io.File',src); g=javaObject('java.io.File',dst);
o=javaArray('java.nio.file.CopyOption',1);
o(1)=javaMethod('valueOf','java.nio.file.StandardCopyOption','ATOMIC_MOVE');
javaMethod('move','java.nio.file.Files',f.toPath(),g.toPath(),o);
end
