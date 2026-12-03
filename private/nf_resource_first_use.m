function [guard,progress]=nf_resource_first_use(folder,artifacts,maxIdle,refresh)
% NF_RESOURCE_FIRST_USE  Serialize profile creation with a progress-aware lock.
% Atomic mkdir claims one host profile. Each calibration step appends a byte
% to the owner's unique file, visible to waiters even on filesystems with
% coarse modification times. Wait as long as progress continues. If activity
% stops, report the path after maxIdle seconds and leave the owner untouched.
% maxIdle defaults to 300 s between completed calibration steps. Return an
% empty guard for an existing snapshot unless refresh requests a new fit. The progress
% callback never captures the guard and cannot release another writer's lock.
if nargin<3, maxIdle=300; end
if nargin<4, refresh=false; end
lock=fullfile(folder,'first-use.lock');
guard=[]; progress=@() []; lastSize=NaN; idle=tic;
while true
    if ~refresh && all(cellfun(@isfile,artifacts)), return; end
    [ok,msg]=mkdir(lock);
    if ok && isempty(msg)
        marker=[tempname(lock) '.pulse'];
        fid=fopen(marker,'wb');
        if fid<0
            rmdir(lock); error('NeuroFreq:ResourceStorage','Cannot create first-use activity marker in %s.',lock);
        end
        fclose(fid);
        guard=onCleanup(@() release(lock,marker));
        progress=@() signal_progress(marker);
        return
    end
    if ~isfolder(lock)
        if ~refresh && all(cellfun(@isfile,artifacts)), return; end
        if ok, continue; end
        error('NeuroFreq:ResourceStorage','Cannot acquire %s: %s',lock,msg);
    end
    markers=dir(fullfile(lock,'*.pulse'));
    bytes=sum([markers.bytes]);
    if ~isequal(bytes,lastSize), lastSize=bytes; idle=tic; end
    if toc(idle)>maxIdle
        error('NeuroFreq:ResourceBusy', ...
            'No first-use activity for %.0f seconds at %s. Verify that its owner has exited before recovering this lock.',maxIdle,lock);
    end
    pause(.10);
end
end

function signal_progress(marker)
% Open an existing file in update mode. If a lock was externally removed,
% fail without recreating an obsolete ownership claim in a replacement lock.
fid=fopen(marker,'r+b');
if fid<0, error('NeuroFreq:ResourceStorage','First-use activity marker disappeared.'); end
ok=fseek(fid,0,'eof')==0 && fwrite(fid,uint8(1),'uint8')==1;
status=fclose(fid);
if ~ok || status~=0, error('NeuroFreq:ResourceStorage','Could not publish first-use progress.'); end
end

function release(lock,marker)
% Delete only this process's marker. Never recursively remove lock contents.
if isfile(marker)
    delete(marker);
    rmdir(lock);
end
end
