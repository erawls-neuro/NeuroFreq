function rows = nf_deploy_addon_mex(root,providers)
% Report native artifacts belonging to the providers selected by nf_install.
% Selection is authoritative: inspect path entries and their MATLAB lookup
% namespaces (private, +package and @class). Catalogued binaries activated by
% vendors at run time are inspected by their known names and locations only.
% This function never adds paths, loads a binary, or runs a vendor builder.
%
% Return one record per target with paths to host-compatible binaries, foreign
% binaries and candidate source files. Vendor builds can require their own libraries
% or build system.
rows=struct('provider',{},'name',{},'directory',{},'kind',{},'localBinaries',{}, ...
    'foreignBinaries',{},'sources',{},'unresolvedSources',{},'status',{},'detail',{});
if ~isfield(providers,'scopePaths'), return; end
selected=providers.scopePaths(:).';
if isfield(providers,'eeglabRoot') && ~isempty(providers.eeglabRoot)
    selected{end+1}=providers.eeglabRoot;
end
selected=cellfun(@(p) absolute_path(root,p),selected,'UniformOutput',false);
selected=unique(selected,'stable');
redundant=nf_canonical(fullfile(root,'dependencies','redundant'));
excluded={};
if isfield(providers,'collisionExcluded')
    excluded=cellfun(@(p) absolute_path(root,p),providers.collisionExcluded,'UniformOutput',false);
end
seen={}; octave=exist('OCTAVE_VERSION','builtin')~=0;
localExtension=['.' lower(mexext)];
for i=1:numel(selected)
    folder=selected{i};
    if isempty(folder) || ~isfolder(folder) || inactive(folder,redundant,excluded), continue, end
    provider=provider_name(root,providers,folder);
    pending={folder};
    while ~isempty(pending)
        here=pending{end}; pending(end)=[];
        if any(strcmp(seen,here)), continue, end
        seen{end+1}=here; %#ok<AGROW>
        entries=dir(here);
        for j=1:numel(entries)
            filename=entries(j).name;
            if entries(j).isdir
                if strcmp(filename,'private') || (~isempty(filename) && any(filename(1)=='+@'))
                    child=nf_canonical(fullfile(here,filename));
                    if nf_under(child,folder) && ~inactive(child,redundant,excluded)
                        pending{end+1}=child; %#ok<AGROW>
                    end
                end
            else
                rows=inspect_file(rows,provider,here,filename,localExtension,octave);
            end
        end
    end
    % These two tools resolve extra binaries themselves. Do not recursively
    % scan the entirety of MatConvNet, EEGLAB plugins or bundled dependencies.
    if isfile(fullfile(folder,'pop_iclabel.m'))
        where=fullfile(folder,'matconvnet','matlab','mex');
        if nf_under(where,folder) && ~inactive(where,redundant,excluded)
            [rows,~]=target(rows,provider,where,'vl_nnconv','mex');
            entries=dir(fullfile(where,'vl_nnconv.*'));
            for j=1:numel(entries)
                if ~entries(j).isdir
                    rows=inspect_file(rows,provider,where,entries(j).name,localExtension,octave);
                end
            end
        end
    end
    if isfile(fullfile(folder,'runamica15.m'))
        [rows,k]=target(rows,provider,folder,'amica15','external-executable');
        programs={'amica15ex','amica15mac','amica15mkl.exe'};
        if ispc, host=3; elseif ismac, host=2; else, host=1; end
        for j=1:numel(programs)
            full=fullfile(folder,programs{j});
            if isfile(full)
                if j==host, rows(k).localBinaries={full};
                else, rows(k).foreignBinaries=append(rows(k).foreignBinaries,full); end
            end
        end
    end
end
for k=1:numel(rows)
    r=rows(k);
    if ~isempty(r.localBinaries)
        rows(k).status='present-unverified';
        if strcmp(r.kind,'external-executable')
            detail='Found the platform-named AMICA executable. Process launch, loader, architecture and MPI compatibility require a vendor runtime check.';
        elseif octave
            detail='The extension matches this interpreter. Octave .mex/.oct filenames do not identify a CPU architecture, Octave ABI, or linked-library set. Validate with the vendor loader or rebuild for this Octave.';
        else
            detail='The MEX extension matches this MATLAB platform. MATLAB release/API compatibility and dynamic libraries still require vendor verification.';
        end
    elseif ~isempty(r.sources)
        rows(k).status='vendor-build-required';
        detail='Recognized a vendor gateway in source. Obtain the upstream build recipe, compiler flags and libraries, or install a matching vendor binary.';
    elseif ~isempty(r.foreignBinaries)
        rows(k).status='foreign-binaries-only';
        detail='Only other-platform or other-interpreter artifacts were found. A matching vendor binary or vendor build is required.';
    elseif ~isempty(r.unresolvedSources)
        rows(k).status='inspect-vendor-build';
        detail='Source mentions a native gateway or imports a MEX API. It may be a helper translation unit or use an upstream build macro. The build target and output name require vendor confirmation.';
    else
        rows(k).status='missing';
        detail='The selected add-on expects this vendor binary. Install its matching distribution or follow its build instructions.';
    end
    rows(k).detail=detail;
end
end

function rows=inspect_file(rows,provider,folder,filename,localExtension,octave)
% Classify one selected-provider file by base name, extension and gateway evidence and
% add it to the matching target.
[~,stem,ext]=fileparts(filename);
ext=lower(ext);
kind='mex';
if strcmp(ext,'.oct')
    kind='oct'; local=octave;
elseif strcmp(ext,localExtension) || any(strcmp(ext,{'.mex','.mexa64','.mexglx','.mexw32','.mexw64', ...
        '.mexmaca64','.mexmaci64','.mexmaci','.mexmac','.mexaarch64','.mexs64','.mexsol', ...
        '.mexsg64','.mexsgi','.mexhp7','.mexhpux','.mexrs6','.mexaxp'}))
    local=strcmp(ext,localExtension);
elseif any(strcmp(ext,{'.c','.cc','.cpp','.cxx','.cu','.f','.f90','.for'}))
    full=fullfile(folder,filename);
    if ~isfile(full), return; end
    [found,potential]=gateway(full,ext);
    if ~found && ~potential, return; end
    [rows,k]=target(rows,provider,folder,stem,kind);
    if found, rows(k).sources=append(rows(k).sources,full);
    else, rows(k).unresolvedSources=append(rows(k).unresolvedSources,full); end
    return
else, return
end
full=fullfile(folder,filename);
if ~isfile(full), return; end
[rows,k]=target(rows,provider,folder,stem,kind);
if local, rows(k).localBinaries=append(rows(k).localBinaries,full);
else, rows(k).foreignBinaries=append(rows(k).foreignBinaries,full); end
end

function [yes,potential]=gateway(file,ext)
% Build ownership and dependencies cannot be established from this signature.
% Strip comments and string literals to avoid declarations copied into help.
%
% Distinguish recognized gateway declarations from unresolved native-source hints
% without compiling provider code.
yes=false; potential=false;
try, code=fileread(file); catch, return, end
if any(strcmp(ext,{'.f','.f90','.for'}))
    code=regexprep(code,'(?m)^([cC*][^\r\n]*|\s*!.*)$','');
    yes=~isempty(regexpi(code,'(?m)^\s*subroutine\s+mexfunction\s*\(','once'));
else
    % First remove a quoted literal or comment in source order, retaining
    % whitespace. This handles URLs and comment markers inside help strings.
    tokens='(?s)/\*.*?\*/|//[^\r\n]*|"(?:\\.|[^"\\])*"|''(?:\\.|[^''\\])*''';
    % Match the include directive as a token before stripping string literals.
    include='(?m)^\h*#\h*include\h*[<"](?:mex\.h|mex\.hpp|mexAdapter\.hpp)[>"]';
    activeIncludes=regexp(code,[include '|' tokens],'match');
    potential=any(~cellfun(@isempty,regexp(activeIncludes,'^\s*#','once')));
    code=regexprep(code,tokens,' ');
    yes=~isempty(regexp(code,'\<mexFunction\s*\([^;{}]*\)\s*\{','once')) || ...
        ~isempty(regexp(code,'\<class\s+MexFunction\s*(?:final\s*)?:\s*(?:public\s+)?matlab::mex::Function','once'));
    potential=potential || ~isempty(regexp(code,'\<mexFunction\>','once'));
end
end

function [rows,k]=target(rows,provider,folder,name,kind)
% Look up or initialize the row keyed by containing directory, target name and kind so
% equal names from different providers stay distinguishable.
k=find(strcmp({rows.directory},folder) & strcmp({rows.name},name) & strcmp({rows.kind},kind),1);
if isempty(k)
    k=numel(rows)+1;
    rows(k)=struct('provider',provider,'name',name,'directory',folder,'kind',kind, ...
        'localBinaries',{{}},'foreignBinaries',{{}},'sources',{{}},'unresolvedSources',{{}},'status','','detail','');
end
end

function paths=append(paths,item)
% Add a discovered native artifact only once while preserving traversal order.
if ~any(strcmp(paths,item)), paths{end+1}=item; end
end

function yes=inactive(folder,redundant,excluded)
% Exclude quarantined and explicitly blocked provider subtrees from the usable native
% inventory.
yes=nf_under(folder,redundant) || any(cellfun(@(p) nf_under(folder,p),excluded));
end

function p=absolute_path(root,p)
% Resolve a stored relative provider path beneath this NF root and preserve external
% absolute paths.
if isempty(p), return; end
if isempty(regexp(p,'^(?:[/\\]|[a-zA-Z]:[/\\])','once')), p=fullfile(root,p); end
p=nf_canonical(p);
end

function name=provider_name(root,providers,folder)
% Attribute a native artifact to the most specific enclosing selected provider root
% for the report.
name='selected provider';
if isfield(providers,'eeglabRoot') && ~isempty(providers.eeglabRoot) && ...
        nf_under(folder,absolute_path(root,providers.eeglabRoot))
    name='EEGLAB';
end
if ~isfield(providers,'addons'), return; end
best=0;
for k=1:numel(providers.addons)
    a=providers.addons(k);
    if ~isfield(a,'root') || isempty(a.root), continue; end
    base=absolute_path(root,a.root);
    if nf_under(folder,base) && numel(base)>best
        best=numel(base);
        if isfield(a,'name') && ~isempty(a.name), name=a.name; else, [~,name]=fileparts(base); end
    end
end
end
