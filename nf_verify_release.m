function report = nf_verify_release(varargin)
% NF_VERIFY_RELEASE  Compare this NF distribution with its bundled release.
% report = nf_verify_release(); inspect missing, modified, added, and unsafe.
% This audit does not contact GitHub, execute addons or rewrite local files.
% The release maintainer uses the read-only 'inventory' form on a clean staged
% export to generate the manifest that will be shipped to users.
%
% The diagnostic inventory mode accepts an explicit distribution root. The ordinary
% call compares release-controlled files against the bundled manifest.
if nargin == 2 && isequal(varargin{1},'inventory')
    report = nf_release_scan(varargin{2});
elseif nargin <= 1
    if nargin, root=varargin{1}; else, root=fileparts(mfilename('fullpath')); end
    report = nf_deploy_integrity(root);
else
    error('NeuroFreq:IntegrityArgument','Expected a distribution root or no arguments.');
end
end
