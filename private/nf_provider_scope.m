function [providers,prior] = nf_provider_scope(root,providers,prior,config,cwd)
% Apply the same ownership boundaries to explicit and inherited paths.
% The parent of HAPPE/scripts/pipeline_steps contains vendored toolboxes.
% A pre-existing genpath(HAPPE) must never reintroduce them. Acquired
% dependencies, including the quarantine tree, are visible only by selection.
%
% Return the filtered provider and inherited paths in their intended resolution order
% for the active call.
if nargin<5, cwd=pwd; end
if nargin<4 || isempty(config), config=struct(); end
if ~isfield(config,'providerRoots'), config.providerRoots={}; end
if ~isfield(config,'collisionExcluded'), config.collisionExcluded={}; end
if ~isfield(config,'collisionCwd'), config.collisionCwd={}; end
if ~isfield(config,'sandboxRoot'), config.sandboxRoot=''; end
if ~iscellstr(config.providerRoots) || ~iscellstr(config.collisionExcluded)
    error('NeuroFreq:InvalidConfiguration','Invalid dependency directory records. Run nf_install again.');
end
root=nf_canonical(root);
owners=resolve(config.providerRoots,root);
eeglab={};
if isfield(config,'eeglabRoot') && ~isempty(config.eeglabRoot)
    eeglab=resolve({config.eeglabRoot},root);
end
excluded=resolve(config.collisionExcluded,root);
cwdConflicts=resolve(config.collisionCwd,root);
sandbox=config.sandboxRoot;
if ~isempty(sandbox), sandbox=nf_canonical(sandbox); end
depot=fullfile(root,'dependencies');
excluded{end+1}=fullfile(depot,'redundant');
providers=providers(:).';
prior=prior(:).';
prior=prior(~cellfun(@isempty,prior));
% A runner gets called many times with the same provider list. Keep the
% canonical path scan per scope, while checking user working-folder bounds
% separately even when two invocations share the same inherited paths.
persistent old result
key={root,providers,prior,owners,excluded,cwdConflicts,sandbox,cwd,eeglab};
if isequal(key,old)
    providers=result{1}; prior=result{2}; return
end
explicit=cellfun(@nf_canonical,providers,'UniformOutput',false);
allowed=true(size(explicit));
for i=1:numel(explicit)
    allowed(i)=isfolder(explicit{i}) && ~within(explicit{i},fullfile(depot,'redundant')) && ...
        ~same_member(explicit{i},excluded);
end
providers=providers(allowed); explicit=explicit(allowed);
current=nf_canonical(cwd);
scoped=under_any(current,owners) || within(current,depot);
if within(current,fullfile(depot,'redundant')) || same_member(current,excluded) || ...
        same_member(current,cwdConflicts) || (scoped && ~same_member(current,explicit))
    error('NeuroFreq:ConflictingCurrentFolder', ...
        'The current folder is inside an inactive dependency: %s. Change folders before running NeuroFreq.',cwd);
end
% MATLAB/Octave may start with an unselected HAPPE or MADE tree already
% on path. Identify the enclosing distribution from its stage sentinel.
% Reuse ancestor observations across the load path.
members=containers.Map('KeyType','char','ValueType','any');
[bundled,currentEEG]=ownership(current);
if (bundled && ~same_member(current,explicit)) || ...
        (~isempty(currentEEG) && ~same_member(currentEEG,eeglab))
    error('NeuroFreq:ConflictingCurrentFolder','The current folder is inside an unselected bundled toolbox: %s.',cwd);
end
keep=true(size(prior));
for i=1:numel(prior)
    folder=nf_canonical(prior{i});
    % nf_run inserts only the verified NF source folders separately.
    [bundle,enclosingEEG]=ownership(folder);
    keep(i)=~within(folder,root) && ...
        (isempty(sandbox) || ~within(folder,sandbox)) && ~under_any(folder,owners) && ...
        ~under_any(folder,excluded) && ~bundle && isempty(enclosingEEG);
end
prior=prior(keep);
old=key; result={providers,prior};

    function [bundle,owner]=ownership(folder)
        % Accumulate ancestor markers from root to leaf. A vendored EEGLAB
        % below HAPPE inherits both boundaries. The closest eeglab.m wins.
        chain={}; bundle=false; owner='';
        while ~isempty(folder)
            if isKey(members,folder)
                found=members(folder); bundle=found{1}; owner=found{2}; break
            end
            chain{end+1}=folder; %#ok<AGROW>
            parent=fileparts(folder);
            if strcmp(parent,folder), break; end
            folder=parent;
        end
        for a=numel(chain):-1:1
            folder=chain{a};
            bundle=bundle || isfile(fullfile(folder,'scripts','pipeline_steps','happe_detectBadChans.m')) || ...
                isfile(fullfile(folder,'adjusted_adjust_scripts','adjusted_ADJUST.m'));
            if ~isempty(eeglab) && isfile(fullfile(folder,'eeglab.m')), owner=folder; end
            members(folder)={bundle,owner};
        end
    end
end

function paths=resolve(paths,root)
% Resolve stored relative provider paths against the selected checkout and
% canonicalize each path for comparison.
paths=paths(:).';
for i=1:numel(paths)
    p=paths{i};
    if isempty(regexp(p,'^(?:[/\\]|[A-Za-z]:[/\\])','once')), p=fullfile(root,p); end
    paths{i}=nf_canonical(p);
end
end

function yes=within(p,parent)
% Test path equality or descent on a complete component boundary using the host's case
% convention.
if ispc, p=lower(p); parent=lower(parent); end
yes=strcmp(p,parent);
if ~yes
    if parent(end)~=filesep, parent=[parent filesep]; end
    yes=strncmp(p,parent,numel(parent));
end
end

function yes=under_any(p,roots)
% Return whether the candidate is located in any of the supplied roots, including the
% roots themselves.
yes=false;
for i=1:numel(roots)
    if within(p,roots{i}), yes=true; return; end
end
end

function yes=same_member(p,items)
% Compare a path to listed entries using Windows case-insensitive matching when
% applicable.
if ispc, yes=any(strcmpi(p,items)); else, yes=any(strcmp(p,items)); end
end
