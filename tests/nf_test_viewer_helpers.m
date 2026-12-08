function cleanup = nf_test_viewer_helpers(root)
% Make the exact private viewer sources callable by numerical tests outside
% their parent directory. MATLAB enforces private scope even with addpath.
% Keep this temporary path alive only for the assertions that call them.
stage = tempname;
mkdir(stage);
original = path;
cleanup = onCleanup(@() restore(original,stage));
copyfile(fullfile(root,'private','nf_viewer_*.m'),stage);
addpath(stage);
end

function restore(original,stage)
path(original);
rmdir(stage,'s');
end
