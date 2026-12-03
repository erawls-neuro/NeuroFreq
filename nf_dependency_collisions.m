function [safePaths,audit]=nf_dependency_collisions(root,paths,mode,eeglabRoot,packages)
% NF_DEPENDENCY_COLLISIONS Audit public names and vendors' embedded packages.
% [dirs,r] = nf_dependency_collisions(root,paths,'audit',eeglabRoot,packages)
% The optional package records supply key, root, paths and probes from the
% installer's actual provider selection. Paths are ordered highest first.
% 'apply' moves proven exact duplicates inside installer-owned downloads to
% dependencies/redundant/<transaction>/files. Use nf_restore_collisions to
% undo a transaction. 'audit' does not create files or change the MATLAB path.
% Divergent ordinary providers remain in their original order. If a selected
% directory would shadow an interpreter builtin/toolbox implementation, a
% non-identical implementation is preserved and its directory withheld.
%
% Inspect the selected provider paths before activating them. audit.findings records
% the two providers and a reason for each decision. audit.moves contains proposed
% source/reference pairs and audit.transaction identifies a completed quarantine when
% applicable.
if nargin<3, mode='audit'; end
if nargin<4, eeglabRoot=''; end
if nargin<5, packages=struct('key',{},'root',{},'paths',{},'probes',{}); end
if ~any(strcmp(mode,{'audit','apply'})), error('NeuroFreq:CollisionMode','Use audit or apply.'); end
root=nf_canonical(root); apply=strcmp(mode,'apply');
if apply, nf_collision_journal('recover',root,[]); end
paths=canonical_paths(paths); quarantine=fullfile(root,'dependencies','redundant');
items=struct('symbol',{},'classification',{},'winner',{},'other',{},'action',{},'reason',{});
moves=struct('source',{},'reference',{},'kind',{});
blocked={}; directories={};
for k=1:numel(paths)
    folder=paths{k};
    if nf_under(folder,quarantine) || special_directory(folder)
        blocked{end+1}=folder; %#ok<AGROW>
    else
        directories{end+1}=folder; %#ok<AGROW>
    end
end
% Identify vendor-within-vendor copies before comparing individual symbols.
protected={};
for k=1:numel(packages)
    pk=packages(k);
    for j=1:numel(pk.paths)
        for n=1:numel(pk.probes)
            f=fullfile(pk.paths{j},[pk.probes{n} '.m']);
            if isfile(f), protected{end+1}=nf_canonical(f); end %#ok<AGROW>
        end
    end
    if isfield(pk,'requiredFiles')
        for n=1:numel(pk.requiredFiles)
            protected{end+1}=nf_canonical(fullfile(pk.root,pk.requiredFiles{n})); %#ok<AGROW>
        end
    end
end
bundles=nf_collision_bundles(root,packages,eeglabRoot);
for k=1:numel(bundles)
    b=bundles(k);
    if strcmp(b.equivalence,'identical') && nf_collision_owned(root,b.source) && can_move(b.source)
        propose(b.source,b.reference,'directory');
    end
end
% Index only visible callable names. Count private/class/package context
% explicitly: foo(), pkg.foo(), and @A/foo.m have independent lookup rules.
rows=struct('symbol',{},'file',{},'folder',{},'scope',{},'role',{});
for k=1:numel(directories)
    ref=exports(directories{k},'dependency',true);
    if ~isempty(ref), rows=[rows; ref(:)]; end %#ok<AGROW>
end
if ~isempty(rows)
    targets=unique({rows.symbol});
    systemRoot=nf_canonical(matlabroot);
    nfDirs=nf_source_dirs(root);
    ambient=canonical_paths(strsplit(path,pathsep));
    for k=1:numel(nfDirs)
        ref=exports(nfDirs{k},'nf',true);
        hit=ref(ismember({ref.symbol},targets));
        if ~isempty(hit), rows=[rows; hit(:)]; end %#ok<AGROW>
    end
    for k=1:numel(ambient)
        d=ambient{k};
        if any(strcmp(d,directories)) || nf_under(d,root) || special_directory(d), continue; end
        role='ambient'; if nf_under(d,systemRoot), role='runtime'; end
        % Search ordinary and qualified names actually exported by providers.
        ref=exports(d,role,any(contains_dot(targets)));
        hit=ref(ismember({ref.symbol},targets));
        if ~isempty(hit), rows=[rows; hit(:)]; end %#ok<AGROW>
    end
    [sorted,idx]=sort({rows.symbol});
    starts=[1 find(~strcmp(sorted(1:end-1),sorted(2:end)))+1]; stops=[starts(2:end)-1 numel(sorted)];
    compared=containers.Map('KeyType','char','ValueType','logical');
    for g=1:numel(starts)
        group=rows(idx(starts(g):stops(g)));
        dep=group(strcmp({group.role},'dependency')); if isempty(dep), continue; end
        sys=group(strcmp({group.role},'runtime')); nf=group(strcmp({group.role},'nf'));
        inherited=group(strcmp({group.role},'ambient'));
        symbol=group(1).symbol;
        builtin=isempty(strfind(symbol,'.')) && exist(symbol,'builtin')==5; %#ok<STREMP>
        if builtin || ~isempty(sys)
            if isempty(sys), win=struct('file',['built-in ' symbol],'folder','','scope','public'); else, win=sys(1); end
            for p=1:numel(dep)
                classify(win,dep(p),true);
            end
        elseif ~isempty(nf)
            for p=1:numel(dep), classify(nf(1),dep(p),false); end
        else
            % First selected provider wins, even if it is external or read-only.
            for p=2:numel(dep), classify(dep(1),dep(p),false); end
        end
        for p=1:numel(inherited)
            if ~strcmp(inherited(p).file,dep(1).file)
                add(symbol,'ambient-shadow',dep(1).file,inherited(p).file,'preserve', ...
                    'An ordinary caller path supplies another implementation; the selected NF path takes precedence.');
            end
        end
    end
end
% Coalesce all candidates before any move. Never take a file from inside a
% selected survivor or quarantine a winner needed by another planned move.
moves=coalesce(moves);
for k=1:numel(moves)
    if strcmp(moves(k).kind,'directory'), blocked{end+1}=moves(k).source; end %#ok<AGROW>
end
blocked=unique(blocked,'stable');
safePaths=directories;
for k=1:numel(blocked)
    % Withhold only the specific path. A legitimate sibling/subpath may have
    % unique exports. Whole-tree quarantines additionally remove descendants.
    tree=~isempty(moves) && any(strcmp({moves.source},blocked{k}) & strcmp({moves.kind},'directory'));
    if tree || nf_under(blocked{k},quarantine)
        keep=~cellfun(@(d) nf_under(d,blocked{k}),safePaths);
    else
        keep=~strcmp(safePaths,blocked{k});
    end
    safePaths=safePaths(keep);
end
tx='';
if apply && ~isempty(moves), tx=nf_collision_journal('apply',root,moves); end
audit=struct('mode',mode,'findings',items,'moves',moves,'bundles',bundles, ...
    'excludedPaths',{blocked},'scopePaths',{safePaths},'transaction',tx);

    function classify(win,other,protect)
    % Record both paths when two exported symbols compete. Use exact tree or file
    % identity and ownership before proposing a move. A differing public
    % implementation keeps its path precedence.
        if strcmp(win.file,other.file), return; end
        % A provider selected directly from the interpreter's installation
        % is already the protected copy. Never remove a system path.
        if protect && nf_under(other.folder,systemRoot), return; end
        if ~isempty(win.folder) && ~strcmp(win.folder,other.folder)
            pair=[win.folder char(1) other.folder];
            if ~isKey(compared,pair)
                compared(pair)=true;
                % Fast root-shape screening limits deep comparisons to trees
                % capable of being identical. Include differing data and hidden files.
                if ~nf_under(win.folder,other.folder) && ~nf_under(other.folder,win.folder) && ...
                        same_top(win.folder,other.folder) && nf_collision_content('equal',win.folder,other.folder)
                    action='preserve';
                    if nf_collision_owned(root,other.folder) && ~any(strcmp(other.folder,{packages.root})) && ...
                            ~strcmp(other.folder,eeglabRoot) && can_move(other.folder)
                        propose(other.folder,win.folder,'directory'); action='quarantine';
                    end
                    add(other.symbol,'exact-directory',win.folder,other.folder,action, ...
                        'Complete directory names, types, sizes and bytes agree.');
                end
            end
        end
        if isempty(win.folder), equal=false; else, equal=nf_collision_content('equal',win.file,other.file); end
        if equal && can_move(other.file) && movable_file(root,other,win)
            propose(other.file,win.file,'file');
            add(other.symbol,'exact-file',win.file,other.file,'quarantine','File bytes and extension match in a portable public function.');
        elseif protect
            % Even an identical external runtime shadow is withheld because
            % the installer cannot promise the external file stays identical.
            blocked{end+1}=other.folder;
            add(other.symbol,'runtime-shadow',win.file,other.file,'withhold-directory', ...
                'Protected interpreter symbol. Its dependency path is disabled and the original is preserved.');
        elseif equal
            add(other.symbol,'exact-file',win.file,other.file,'preserve','Read-only, namespaced, native or context-sensitive provider.');
        else
            add(other.symbol,'divergent',win.file,other.file,'path-precedence', ...
                'Distinct implementations are preserved. Existing selected-provider order determines resolution.');
        end
    end
    function add(sym,kind,winner,other,action,reason)
    % Append a finding to the enclosing audit, including the winning provider,
    % affected symbol and action the installer can report.
        items(end+1)=struct('symbol',sym,'classification',kind,'winner',winner,'other',other,'action',action,'reason',reason);
    end
    function allowed=can_move(src)
    % Refuse a source that contains any protected path. Moving its parent would also
    % remove the protected provider.
        allowed=~any(cellfun(@(f) nf_under(f,src),protected));
    end
    function propose(src,ref,kind)
    % Queue the source and comparison reference for later processing. The discovery
    % pass does not move files while enumerating names.
        moves(end+1)=struct('source',src,'reference',ref,'kind',kind);
    end
end

function out=canonical_paths(paths)
% Deduplicate existing directories in first-seen order so the audit reproduces the
% proposed search precedence.
out={};
for k=1:numel(paths)
    if ~isempty(paths{k}) && isfolder(paths{k}), out{end+1}=nf_canonical(paths{k}); end %#ok<AGROW>
end
out=unique(out,'stable');
end
function out=exports(folder,role,qualified)
% Enumerate callable names, including eligible qualified names, retaining the winning
% extension for each name in a single folder.
out=struct('symbol',{},'file',{},'folder',{},'scope',{},'role',{});
todo={folder,''};
exts={['.' mexext],'.p','.m','.mlx','.mlapp','.slx','.mdl'};
if exist('OCTAVE_VERSION','builtin'), exts=[{'.oct'} exts]; end
while ~isempty(todo)
    d=todo{end,1}; prefix=todo{end,2}; todo(end,:)=[];
    files=dir(d); here=struct('symbol',{},'file',{},'folder',{},'scope',{},'role',{}); rank=[];
    for k=1:numel(files)
        n=files(k).name; f=fullfile(d,n);
        if files(k).isdir
            if qualified && numel(n)>1 && any(n(1)=='+@') && isvarname(n(2:end)) && strcmp(nf_canonical(f),f)
                if n(1)=='@', token=['@' n(2:end)]; else, token=n(2:end); end
                todo(end+1,:)={f,[prefix token '.']}; %#ok<AGROW>
            end
            continue
        end
        [~,stem,ext]=fileparts(n); priority=find(strcmpi(ext,exts),1);
        if isempty(priority) || ~isvarname(stem), continue; end
        scope='public'; if ~isempty(prefix), scope='qualified'; end
        sym=[prefix stem]; hit=find(strcmp({here.symbol},sym),1);
        entry=struct('symbol',sym,'file',f,'folder',folder,'scope',scope,'role',role);
        if isempty(hit), here(end+1)=entry; rank(end+1)=priority; %#ok<AGROW>
        elseif priority<rank(hit), here(hit)=entry; rank(hit)=priority; end
    end
    if ~isempty(here), out=[out here]; end %#ok<AGROW>
end
end
function yes=special_directory(d)
% Detect private, package or class components in a path. Their functions resolve under
% different visibility rules from ordinary search-path entries.
yes=~isempty(regexp(strrep(d,filesep,'/'),'(^|/)(private|[+@][^/]+)(/|$)','once'));
end
function hits=contains_dot(names)
% Return one logical value per name to distinguish qualified exports from unqualified
% names.
hits=~cellfun(@isempty,strfind(names,'.'));
end
function yes=same_top(a,b)
% Compare sorted immediate directory names as a cheap preliminary filter before
% checking the contents of two trees.
x=dir(a); y=dir(b);
yes=isequal(sort({x.name}),sort({y.name}));
end
function yes=movable_file(root,other,win)
% Permit moving a duplicate only when its owner, extension, neighboring files and
% MATLAB source pass the relocation checks. Relative file access makes a
% byte-identical implementation location-sensitive.
[~,sym,ext]=fileparts(other.file);
[~,~,wext]=fileparts(win.file);
yes=nf_collision_owned(root,other.file) && strcmp(ext,'.m') && strcmp(wext,ext) && ...
    strcmp(other.scope,'public') && strcmp(win.scope,'public');
if ~yes, return; end
% Private helpers can differ even when their callers have identical bytes.
% Avoid moving context-sensitive definitions, sibling compiled variants, and
% functions that locate data relative to their original physical location.
% This also leaves class constructors and package/class methods in context.
a=dir(fullfile(other.folder,[sym '.*'])); b=dir(fullfile(win.folder,[sym '.*']));
if numel(a)~=1 || numel(b)~=1 || isfolder(fullfile(other.folder,'private')) || isfolder(fullfile(win.folder,'private'))
    yes=false; return
end
text=fileread(other.file);
yes=isempty(regexp(text,'\<(classdef|mfilename|which|load|run|fopen|eval|evalin|addpath|genpath|cd|dir|imread|readtable|readmatrix)\>','once'));
end
function out=coalesce(proposals)
% Remove overlapping proposals, so moving a whole subtree does not leave another
% pending request to move its child.
out=proposals([]);
if isempty(proposals), return; end
% Parent directories precede individual files. A retained reference must
% still exist after every move; chains and movement of a winner are skipped.
[~,order]=sort(cellfun(@numel,{proposals.source}));
for k=order
    c=proposals(k); blocked=false;
    for i=1:numel(out)
        if nf_under(c.source,out(i).source) || nf_under(c.reference,out(i).source) || nf_under(out(i).reference,c.source)
            blocked=true; break
        end
    end
    if ~blocked, out(end+1)=c; end %#ok<AGROW>
end
end
