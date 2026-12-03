function test_nf_deploy_addon_mex(root)
% Inventory only active vendor scopes; inspecting untrusted candidate files
% does not load them, execute install scripts, or modify any selected path.
%
% Compare local, foreign and unresolved gateway records across scoped add-on paths,
% ordinary subdirectories and quarantine.
if nargin==0, root=fileparts(fileparts(mfilename('fullpath'))); end
prior=path; restore=onCleanup(@() path(prior)); %#ok<NASGU>
addpath(fullfile(root,'private'));
fixture=tempname; mkdir(fixture);
cleanup=onCleanup(@() rmdir(fixture,'s')); %#ok<NASGU>
h=fullfile(fixture,'HAPPE'); active=fullfile(h,'scripts','pipeline_steps'); mkdir(active);
priv=fullfile(active,'private'); scoped=fullfile(active,'+nested','@Cleaner','private'); mkdir(priv); mkdir(scoped);
foreign='.mexw64'; if strcmpi(mexext,'mexw64'), foreign='.mexa64'; end
put(fullfile(priv,['pair.' mexext]),'inert filename fixture, never loaded');
put(fullfile(priv,['pair' foreign]),'other platform');
put(fullfile(priv,'pair.cpp'),sprintf('#include "mex.h"\nextern "C" void mexFunction(int x, void* y) { }'));
put(fullfile(active,['legacy' foreign]),'foreign');
put(fullfile(scoped,'kernel.cpp'),sprintf('#include "mexAdapter.hpp"\nclass MexFunction final : public matlab::mex::Function { };'));
put(fullfile(active,'helper.c'),sprintf('#include "mex.h"\nint helper() { return 0; }'));
put(fullfile(active,'notes.c'),sprintf('/* #include "mex.h"\n void mexFunction(void) { } */\nchar *s="mexFunction(int n) { }";'));
hidden=fullfile(h,'EEGLAB','oldcopy'); mkdir(hidden);
put(fullfile(hidden,['buried.' mexext]),'not selected');
ordinary=fullfile(active,'demos'); mkdir(ordinary); put(fullfile(ordinary,['demo.' mexext]),'not selected');
blocked=fullfile(active,'+excluded'); mkdir(blocked); put(fullfile(blocked,['bad.' mexext]),'excluded');
quarantine=fullfile(fixture,'dependencies','redundant','run'); mkdir(quarantine);
put(fullfile(quarantine,['duplicate.' mexext]),'quarantined');
ic=fullfile(fixture,'ICLabel'); mkdir(ic); put(fullfile(ic,'pop_iclabel.m'),'function pop_iclabel; end');
icMex=fullfile(ic,'matconvnet','matlab','mex'); mkdir(icMex);
put(fullfile(icMex,['other.' mexext]),'hidden until vendor setup');
am=fullfile(fixture,'amica'); mkdir(am); put(fullfile(am,'runamica15.m'),'function runamica15; end');
if ispc, amicaName='amica15mkl.exe'; elseif ismac, amicaName='amica15mac'; else, amicaName='amica15ex'; end
put(fullfile(am,amicaName),'filename fixture');
p=struct('scopePaths',{{fullfile('HAPPE','scripts','pipeline_steps'),'ICLabel','amica',quarantine}}, ...
    'collisionExcluded',{{blocked}},'eeglabRoot','');
p.addons=struct('name',{'HAPPE','ICLabel','AMICA'},'root',{'HAPPE','ICLabel','amica'},'paths',{{active},{ic},{am}});
before=path; rows=nf_deploy_addon_mex(fixture,p); assert(strcmp(before,path));
assert(numel(rows)==6);
n={rows.name}; assert(~any(ismember(n,{'buried','demo','bad','duplicate','other','notes'})));
x=rows(strcmp(n,'pair')); assert(strcmp(x.status,'present-unverified') && strcmp(x.provider,'HAPPE'));
assert(numel(x.localBinaries)==1 && numel(x.foreignBinaries)==1 && numel(x.sources)==1);
x=rows(strcmp(n,'kernel')); assert(strcmp(x.status,'vendor-build-required') && strcmp(x.directory,scoped));
x=rows(strcmp(n,'legacy')); assert(strcmp(x.status,'foreign-binaries-only'));
x=rows(strcmp(n,'helper')); assert(strcmp(x.status,'inspect-vendor-build') && isscalar(x.unresolvedSources));
x=rows(strcmp(n,'vl_nnconv')); assert(strcmp(x.status,'missing') && strcmp(x.directory,icMex));
x=rows(strcmp(n,'amica15')); assert(strcmp(x.status,'present-unverified') && strcmp(x.kind,'external-executable'));
put(fullfile(icMex,['vl_nnconv.' mexext]),'inert fixture');
rows=nf_deploy_addon_mex(fixture,p); x=rows(strcmp({rows.name},'vl_nnconv'));
assert(strcmp(x.status,'present-unverified') && strcmp(x.provider,'ICLabel'));
assert(isempty(nf_deploy_addon_mex(fixture,struct())));
end

function put(file,data)
% Write inert fixture data and check the write count and close status before inventory
% scans the target.
f=fopen(file,'wb'); assert(f>=0); count=fwrite(f,data,'char'); assert(fclose(f)==0 && count==numel(data));
end
