# Editable NeuroFreq functions

Use `file = nf_sandbox('setutilities/nf_epoch.m')` to make an editable copy, then open `file` in your editor. Repeating the command preserves the existing copy. If the installed original was already edited, NF warns before copying those local bytes. The release audit continues to report the changed original until its release bytes are restored.

The default editing directory is `fullfile(prefdir,'NeuroFreq','sandbox')`. It stays writable when many users share a read-only NeuroFreq installation. `nf_sandbox()` returns its absolute path. Set `NF_SANDBOX_HOME` to an absolute directory to select another location, including a personal subdirectory of this folder.

Use `result = nf_sandbox('run','setutilities/nf_epoch.m',args{:})` to execute the copied MATLAB function with configured NF dependencies. Its own folder is added during that call, so sibling copies can also be visible. The original path is restored even on error. Private helpers, class and package methods retain MATLAB's native visibility rules. Copy the owning public function and any needed private files with their relative locations when experimenting with them. Native C/C++ and script sources can also be copied for editing, although this command executes only ordinary MATLAB functions.
