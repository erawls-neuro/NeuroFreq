function yes=nf_collision_owned(root,p)
% Only installer-versioned cache payloads can enter the quarantine. A user's
% manually placed dependencies and any symlink in a candidate path are excluded.
%
% Check the canonical path and the installer's expected cache layout before accepting
% a candidate for relocation.
yes=false;
if ~strcmp(nf_canonical(p),p), return; end
prefix=[fullfile(root,'dependencies','_nf_local') filesep];
if ~strncmp(p,prefix,numel(prefix)), return; end
s=strrep(p(numel(prefix)+1:end),filesep,'/');
yes=~isempty(regexp(s,'^(packages/[^/]+/copy-[^/]+/|eeglab/[^/]+/).+','once'));
end
