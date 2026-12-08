function [providers,cleanup] = nf_test_ica_rank_providers(stage)
% NF_TEST_ICA_RANK_PROVIDERS  Materialize isolated ICA test-only providers.
%
% [PROVIDERS,CLEANUP] = NF_TEST_ICA_RANK_PROVIDERS(STAGE) copies inert
% .m.txt templates into a new STAGE/providers directory with executable .m
% names. The caller owns path activation and must retain CLEANUP until its
% test ends. The fixture source tree contains no callable MATLAB functions,
% so adding the entire NF source tree with genpath cannot activate doubles
% that impersonate EEGLAB, ICA solvers, or their dependency functions.
testDirectory=fileparts(mfilename('fullpath'));
fixtureRoot=fullfile(testDirectory,'fixtures');
directories=strsplit(genpath(fixtureRoot),pathsep);
for k=1:numel(directories)
    if isempty(directories{k}), continue; end
    assert(isempty(dir(fullfile(directories{k},'*.m'))), ...
        'nf_test_ica_rank_providers:ExecutableSourceFixture', ...
        'Fixture sources must be inert templates, never executable .m files.');
end
templates=fullfile(fixtureRoot,'ica_rank_options');
files=dir(fullfile(templates,'*.m.txt'));
assert(~isempty(files),'nf_test_ica_rank_providers:MissingTemplates', ...
    'The inert ICA provider templates were not found.');
providers=fullfile(stage,'providers');
assert(exist(providers,'file')==0, ...
    'nf_test_ica_rank_providers:DestinationExists', ...
    'The disposable provider directory must not already exist.');
mkdir(providers);
cleanup=onCleanup(@() remove_providers(providers));
for k=1:numel(files)
    destinationName=files(k).name(1:end-4); % remove only the final .txt
    [copied,message]=copyfile(fullfile(templates,files(k).name), ...
        fullfile(providers,destinationName));
    assert(copied,'nf_test_ica_rank_providers:CopyFailed','%s',message);
end
end

function remove_providers(providers)
if exist(providers,'dir')==7, rmdir(providers,'s'); end
end
