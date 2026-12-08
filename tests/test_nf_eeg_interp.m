function test_nf_eeg_interp(eeglabDirectory)
% TEST_NF_EEG_INTERP  Optional real-EEGLAB singleton interpolation regression.
% A scalar Legendre recurrence independently constructs the installed
% spherical equations. Test montage/numeric targets, continuous/epoched
% data, both exposed spline parameter sets and unchanged direct dispatch.
if nargin<1
    fprintf('SKIP test_nf_eeg_interp: provide an installed EEGLAB directory.\n');
    return
end
root=fileparts(fileparts(mfilename('fullpath')));
savedPath=path;
restore=onCleanup(@() path(savedPath)); %#ok<NASGU>
addpath(genpath(fullfile(eeglabDirectory,'functions')));
addpath(genpath(fullfile(eeglabDirectory,'plugins','dipfit')));
addpath(fullfile(root,'preprocessing','hnf_preprocessing'));
provider=which('eeg_interp');
before=hnf_file_sha256(provider);
source=fileread(provider);
affected=exist('OCTAVE_VERSION','builtin') && ...
    ~isempty(strfind(source,'squeeze(L(1,:,:))')); %#ok<STREMP>
for method={'spherical','sphericalKang'}
    if strcmp(method{1},'spherical'), params=[0 4 7]; else, params=[1e-8 3 50]; end
    for count=[1 3]
        e=eeg_emptyset;
        e.nbchan=6; e.pnts=32; e.trials=count; e.srate=128;
        e.xmin=0; e.xmax=31/128;
        e.data=reshape(sin(1:6*32*count),6,32,count);
        xyz=[1 0 0;0 1 0;0 0 1;-1 0 0;0 -1 0;0 0 -1];
        for k=1:6
            e.chanlocs(k)=struct('labels',sprintf('C%d',k),'X',xyz(k,1), ...
                'Y',xyz(k,2),'Z',xyz(k,3),'type','EEG');
        end
        e=eeg_checkset(e);
        montage=e.chanlocs;
        donors=[1 3 4 5 6];
        expected=reference(double(reshape(e.data(donors,:,:),5,[])), ...
            xyz(donors,:),xyz(2,:),params);
        reduced=pop_select(e,'nochannel',2);
        for targetKind={'montage','numeric'}
            if strcmp(targetKind{1},'montage'), input=reduced; targets=montage;
            else, input=e; targets=2; end
            currentPath=path;
            [out,execution]=hnf_eeg_interp(input,targets,method{1});
            assert(strcmp(path,currentPath),'Temporary vendor adapter path was retained.');
            assert(execution.adapterApplied==logical(affected));
            assert(out.nbchan==6 && out.pnts==32 && out.trials==count);
            assert(isequal({out.chanlocs.labels},{montage.labels}));
            difference=double(reshape(out.data(2,:,:),1,[]))-expected;
            tolerance=256*eps(class(out.data))*max(1,max(abs(expected)));
            assert(max(abs(difference))<tolerance,'Singleton interpolation changed the installed spline equations.');
            assert(isequal(out.data(donors,:,:),cast(e.data(donors,:,:),class(out.data))));
            if execution.adapterApplied
                assert(strcmp(execution.providerSHA256,before));
                assert(strcmp(execution.sourceExpression,'squeeze(L(1,:,:))'));
                assert(strcmp(execution.executionExpression,'reshape(L(1,:,:),size(EI))'));
            end
        end
        reduced=pop_select(e,'nochannel',[2 5]);
        direct=eeg_interp(reduced,montage,method{1});
        [wrapped,execution]=hnf_eeg_interp(reduced,montage,method{1});
        assert(~execution.adapterApplied && isequaln(direct,wrapped));
    end
end
% Adding a sensor must remap the retained model's sensor indices without
% conflating its two components with its five fitted electrodes.
reduced=pop_select(e,'nochannel',2);
reduced.icaweights=[eye(2) zeros(2,3)]; reduced.icasphere=eye(5);
reduced.icawinv=reduced.icaweights'; reduced.icachansind=1:5;
reduced.icaact=[];
[out,~]=hnf_eeg_interp(reduced,montage,'sphericalKang');
assert(size(out.icaweights,1)==2 && size(out.icawinv,1)==5);
assert(isequal(out.icachansind,donors));
assert(isequal(out.chaninfo.icachansind,donors));
assert(strcmp(before,hnf_file_sha256(provider)),'Installed vendor source was modified.');
fprintf('PASS real EEGLAB singleton spherical interpolation, exact source identity and unchanged direct dispatch.\n');
end

function result=reference(values,donors,targets,params)
% Derive the spherical equations without the vendor's N-D legendre layout.
donors=donors./sqrt(sum(donors.^2,2));
targets=targets./sqrt(sum(targets.^2,2));
electrode=kernel(donors,donors,params);
evaluation=kernel(targets,donors,params);
offset=mean(values,1);
coefficients=pinv([electrode+eye(size(electrode))*params(1); ...
    ones(1,size(electrode,1))])*[values-offset;zeros(1,size(values,2))];
result=evaluation*coefficients+offset;
end

function g=kernel(targets,donors,params)
% P_n(x)=((2n-1)xP_(n-1)(x)-(n-1)P_(n-2)(x))/n.
x=1-sqrt((targets(:,1)-donors(:,1)').^2+ ...
    (targets(:,2)-donors(:,2)').^2+(targets(:,3)-donors(:,3)').^2);
previous=ones(size(x)); current=x; g=zeros(size(x));
for n=1:params(3)
    if n==1, polynomial=current;
    else
        polynomial=((2*n-1)*x.*current-(n-1)*previous)/n;
        previous=current; current=polynomial;
    end
    g=g+((2*n+1)/(n^params(2)*(n+1)^params(2)))*polynomial;
end
g=g/(4*pi);
end
