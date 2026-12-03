function test_nf_dependency_collisions()
% Exercise real filesystem moves, duplicate calls, journal recovery, and
% refusal to overwrite or touch external, linked, private or namespace data.
%
% Stage duplicates and divergent implementations beneath disposable provider roots.
% Verify the original filesystem layout after explicit restoration.
tmp=tempname; mkdir(tmp); clean=onCleanup(@() rmdir(tmp,'s')); %#ok<NASGU>
root=fullfile(tmp,'NF'); mkdir(root);
managed=fullfile(root,'dependencies','_nf_local','packages','happe','copy-test');
outside=fullfile(tmp,'upstream'); mkdir(outside);
ee=fullfile(tmp,'EEGLAB'); mkdir(ee);
write(ee,'eeglab.m','function x=eeglab(), x=42; end');
write(ee,'.release','hidden');
mkdir(fullfile(ee,'empty'));
write(ee,'data.bin',uint8([0 13 10 239 255]));
mkdir(managed); nested=fullfile(managed,'extras','EEGLAB'); mkdir(fileparts(nested)); copyfile(ee,nested);
other=fullfile(managed,'archive','EEGLAB'); mkdir(fileparts(other)); copyfile(ee,other); write(other,'.release','differ');
a=fullfile(outside,'scripts'); mkdir(a); b=fullfile(managed,'scripts'); mkdir(b);
write(a,'nfcc_same.m','function x=nfcc_same(), x=8; end'); copyfile(fullfile(a,'nfcc_same.m'),b);
write(a,'nfcc_diff.m','function x=nfcc_diff(), x=1; end'); write(b,'nfcc_diff.m','function x=nfcc_diff(), x=2; end');
write(a,'nfcc_sensitive.m','function x=nfcc_sensitive(), x=mfilename; end'); copyfile(fullfile(a,'nfcc_sensitive.m'),b);
write(a,'nfcc_required.m','function x=nfcc_required(), x=3; end'); copyfile(fullfile(a,'nfcc_required.m'),b);
write(a,'happe_detectBadChans.m','function x=happe_detectBadChans(), x=5; end'); copyfile(fullfile(a,'happe_detectBadChans.m'),b);
write(a,'nfcc_public.m','function x=nfcc_public(), x=1; end');
mkdir(fullfile(b,'+sample')); write(fullfile(b,'+sample'),'nfcc_public.m','function x=nfcc_public(), x=99; end');
mkdir(fullfile(b,'@Sample')); write(fullfile(b,'@Sample'),'floor.m','function x=floor(x), x=0; end');
foreign=fullfile(tmp,'foreign'); mkdir(foreign); copyfile(fullfile(a,'nfcc_same.m'),foreign);
shadow=fullfile(managed,'compat'); mkdir(shadow); write(shadow,'floor.m','function x=floor(x), x=42; end');
write(shadow,'nfcc_unique.m','function x=nfcc_unique(), x=4; end');
fullA=fullfile(outside,'flat'); mkdir(fullA); write(fullA,'nfcc_whole.m','function x=nfcc_whole(), x=1; end');
mkdir(fullfile(fullA,'private')); write(fullfile(fullA,'private'),'readme.txt',uint8([255 1 2 3]));
fullB=fullfile(managed,'flat'); copyfile(fullA,fullB);
fullExternal=fullfile(tmp,'other-provider'); copyfile(fullA,fullExternal);
if isunix
    link=fullfile(fullB,'a-link'); externalData=fullfile(tmp,'keep.txt'); write(tmp,'keep.txt','external');
    aFile=javaObject('java.io.File',link); bFile=javaObject('java.io.File',externalData);
    attr=javaArray('java.nio.file.attribute.FileAttribute',0);
    javaMethod('createSymbolicLink','java.nio.file.Files',aFile.toPath(),bFile.toPath(),attr);
    match=javaObject('java.io.File',fullfile(fullA,'a-link'));
    javaMethod('createSymbolicLink','java.nio.file.Files',match.toPath(),bFile.toPath(),attr);
    [~,l]=nf_dependency_collisions(root,{fullA,fullB},'audit');
    assert(~any(strcmp({l.moves.kind},'directory')));
    javaMethod('delete','java.nio.file.Files',aFile.toPath());
    javaMethod('delete','java.nio.file.Files',match.toPath());
end
paths={a,b,foreign,shadow,fullA,fullB,fullExternal,fullfile(b,'+sample')};
pk=struct('root',managed,'key','happe','paths',{{b}},'probes',{{'happe_detectBadChans'}},'requiredFiles',{{fullfile('scripts','nfcc_required.m')}});
[keep,preview]=nf_dependency_collisions(root,paths,'audit',ee,pk);
assert(~isfolder(fullfile(root,'dependencies','redundant')) && isempty(preview.transaction));
assert(~any(strcmp(keep,shadow)) && ~any(strcmp(keep,fullB)) && any(strcmp(keep,b)));
assert(~any(strcmp({preview.findings.symbol},'sample.nfcc_public')));
assert(~any(strcmp({preview.findings.symbol},'@Sample.floor')));
assert(any(strcmp({preview.findings.classification},'runtime-shadow')));
assert(any(strcmp({preview.findings.classification},'exact-directory') & ...
    strcmp({preview.findings.other},fullExternal) & strcmp({preview.findings.action},'preserve')));
assert(any(strcmp({preview.bundles.source},nested) & strcmp({preview.bundles.equivalence},'identical')));
different=preview.bundles(strcmp({preview.bundles.source},other));
assert(strcmp(different.equivalence,'different') && ismember('eeglab.m',different.comparison.exactFiles));
assert(ismember('.release',different.comparison.differentEntries));
[~,r]=nf_dependency_collisions(root,paths,'apply',ee,pk);
assert(~isempty(r.transaction) && ~isfolder(nested) && ~isfolder(fullB) && ~isfile(fullfile(b,'nfcc_same.m')));
assert(isfolder(other) && isfile(fullfile(a,'nfcc_same.m')) && isfile(fullfile(foreign,'nfcc_same.m')));
assert(isfile(fullfile(b,'nfcc_required.m')) && isfile(fullfile(b,'happe_detectBadChans.m')));
assert(isfile(fullfile(b,'nfcc_diff.m')) && isfile(fullfile(b,'nfcc_sensitive.m')));
assert(isfile(fullfile(shadow,'floor.m')) && any(strcmp(r.excludedPaths,shadow)));
[~,rerun]=nf_dependency_collisions(root,paths,'apply',ee,pk); assert(isempty(rerun.transaction));
write(b,'nfcc_same.m','user replacement');
expect_error(@() nf_restore_collisions(root,r.transaction),'NeuroFreq:CollisionOccupied');
assert(strcmp(fileread(fullfile(b,'nfcc_same.m')),'user replacement') && ~isfolder(nested));
delete(fullfile(b,'nfcc_same.m')); j=nf_restore_collisions(root,r.transaction); assert(strcmp(j.state,'restored'));
assert(isfolder(nested) && isfolder(fullB) && strcmp(fileread(fullfile(b,'nfcc_same.m')),fileread(fullfile(a,'nfcc_same.m'))));
assert(strcmp(fileread(fullfile(nested,'.release')),'hidden'));
nf_restore_collisions(root,r.transaction);
% Recreate a power loss following at least one physical rename. Startup of
% the next installer pass must roll back a moving journal before discovery.
[~,r2]=nf_dependency_collisions(root,paths,'apply',ee,pk);
jr=fullfile(root,'dependencies','redundant',r2.transaction,'journal.mat');
t=load(jr); j=t.j; j.state='moving'; save(jr,'j','-v7');
nf_dependency_collisions(root,{},'apply',ee,struct('root',{},'key',{},'paths',{},'probes',{}));
assert(isfolder(nested) && isfile(fullfile(b,'nfcc_same.m')) && isfolder(fullB));
fprintf('PASS dependency collision detection, quarantine and recovery\n');
end
function write(folder,name,bytes)
% Create a byte-exact file under the fixture directory so equality checks include the
% intended file content.
f=fopen(fullfile(folder,name),'wb'); assert(f>=0); fwrite(f,uint8(bytes),'uint8'); fclose(f);
end
function expect_error(fn,id)
% Compare the observed collision or journal identifier with the one required by this
% failure case.
observed=''; try, fn(); catch e, observed=e.identifier; end
assert(strcmp(observed,id));
end
