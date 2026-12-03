function run_nf_deployment_tests(root)
% Run against this checkout or pass the absolute root of a staged NF release. Tests use
% disposable profiles, source copies and synthetic vendor packages.
%
% Exercise real installation, native repair and resource policy persistence against
% disposable deployment fixtures. A failed assertion identifies the component that
% violated its deployment contract.
if nargin==0, root=fileparts(fileparts(mfilename('fullpath'))); end
before=path; done=onCleanup(@() path(before)); %#ok<NASGU>
addpath(root,'-begin'); addpath(fullfile(root,'tests'),'-begin');
names={'test_nf_dependency_collisions','test_nf_provider_deployment', ...
    'test_nf_deploy_integrity','test_nf_deploy_sandbox','test_nf_deploy_native', ...
    'test_nf_deploy_addon_mex','test_nf_resource_host','test_nf_resource_gpus', ...
    'test_nf_resource_calibrate','test_nf_resource_fit','test_nf_resource_select', ...
    'test_nf_resource_slurm','test_nf_resources_startup','test_nf_resource_wait','test_nf_compute'};
for i=1:numel(names)
    feval(names{i});
    fprintf('PASS %s\n',names{i});
end
end
