function test_hnf_ica_classifier_compatibility()
% TEST_HNF_ICA_CLASSIFIER_COMPATIBILITY  Policy gates and classifier identity.
% Official ADJUST-family choices reject PCA before any data or vendor call.
% Channel-removal policy remains accepted. Native NF methods and other
% component-aware providers are not blocked by unsupported assumptions.
root=fileparts(fileparts(mfilename('fullpath')));
savedPath=path; restore=onCleanup(@() path(savedPath)); %#ok<NASGU>
addpath(fullfile(root,'preprocessing','hnf_preprocessing'));
for caller={'nf_cleanic','nf_preprocess'}
    for method={'adjust','adjustedadjust'}
        try
            hnf_validate_ica_classifier(method{1},'pca',caller{1});
            error('test_hnf_ica_classifier_compatibility:MissingFailure', ...
                'The incompatible published-classifier/PCA choice was accepted.');
        catch problem
            assert(strcmp(problem.identifier,[caller{1} ':IncompatibleRankClassifier']));
            assert(~isempty(strfind(problem.message,'rankDeficiency=''channels'''))); %#ok<STREMP>
        end
        hnf_validate_ica_classifier(method{1},'channels',caller{1});
    end
    for method={'nfadjust','nfadjustedadjust','faster','mara','iclabel','none'}
        for policy={'pca','channels'}
            hnf_validate_ica_classifier(method{1},policy{1},caller{1});
        end
    end
end
for method={'adjust','nfadjust','nfadjustedadjust','faster','mara','iclabel','none'}
    assert(strcmp(hnf_adjust_backend(method{1}),method{1}));
    assert(strcmp(hnf_adjust_backend(method{1},false),method{1}));
end
if exist('OCTAVE_VERSION','builtin')
    for announce=[false true]
        try
            hnf_adjust_backend('adjustedadjust',announce);
            error('test_hnf_ica_classifier_compatibility:MissingFailure', ...
                'The unsupported released Octave provider was substituted or accepted.');
        catch problem
            assert(strcmp(problem.identifier,'NeuroFreq:UnsupportedOctaveAdjustedADJUST'));
        end
    end
else
    assert(strcmp(hnf_adjust_backend('adjustedadjust'),'adjustedadjust'));
    assert(strcmp(hnf_adjust_backend('adjustedadjust',false),'adjustedadjust'));
end
end
