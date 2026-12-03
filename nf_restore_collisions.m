function info=nf_restore_collisions(root,transaction)
% NF_RESTORE_COLLISIONS Restore one installer quarantine without overwriting.
% info = nf_restore_collisions(root, audit.transaction)
% Restoration leaves a completed receipt. Review and rebuild the dependency
% path after changing provider selections. A repeated install reuses its policy.
%
% Pass the transaction recorded by the install audit. Restoration uses its journal to
% resolve original paths and detects conflicting or altered contents.
root=nf_canonical(root);
info=nf_collision_journal('restore',root,transaction);
end
