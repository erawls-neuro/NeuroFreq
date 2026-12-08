function [EEG, execution] = hnf_eeg_interp(EEG, targets, method)
% HNF_EEG_INTERP  Preserve EEGLAB spherical math for singleton Octave targets.
% [EEG,EXECUTION]=HNF_EEG_INTERP(EEG,TARGETS,METHOD) is the three-input
% eeg_interp interface used by NF. MATLAB and unaffected interpolation calls
% execute the installed vendor function directly.
%
% The audited EEGLAB 2026.1.0 Octave legendre loop stores L as degree by
% target by donor. With one target, squeeze(L(1,:,:)) becomes a donor column,
% then implicit expansion produces a square G instead of a single row. The
% NF compatibility calculation below implements the SAME vendor equations,
% coefficient/iteration order, regularization, augmented pinv solve, mean
% removal/restoration and storage. Its sole array-shape correction reshapes
% the zero-order Legendre slice to target-by-donor dimensions explicitly.
% No artificial target, regularization change or scientific substitute is
% used. Installed dependency files are never modified or copied for execution.
%
% This exception is restricted to the exact audited source hash and the
% affected Octave singleton spherical case. Other affected source revisions
% receive an actionable compatibility error rather than an assumed method.
% EXECUTION records installed source identity and the literal shape repair.
% Numeric targets follow vendor pop_select removal; a montage must contain
% every existing channel exactly once and one additional located channel.
provider=which('eeg_interp');
execution=struct('function','eeg_interp','providerPath',provider, ...
    'providerSHA256','','adapterApplied',false,'adapter','vendor-direct', ...
    'sourceExpression','','executionExpression','', ...
    'scope','Installed EEGLAB equations; no scientific-method adaptation.');
if ~exist('OCTAVE_VERSION','builtin') || ...
        ~any(strcmpi(method,{'spherical','sphericalKang','sphericalCRD'})) || ...
        missing_count(EEG,targets)~=1 || isempty(provider) || exist(provider,'file')~=2
    EEG=eeg_interp(EEG,targets,method);
    return
end
source=fileread(provider);
affected='squeeze(L(1,:,:))';
if numel(strfind(source,affected))~=1 || ...
        isempty(regexp(source,'L\s*\(\s*:\s*,\s*:\s*,\s*icol\s*\)\s*=\s*tmpL\s*;', 'once'))
    EEG=eeg_interp(EEG,targets,method);
    return
end
execution.providerSHA256=hnf_file_sha256(provider);
audited='6741f4ae251b5bea54914eb354f2f9039742938095f2b23d833566ae54ded3dc';
if ~strcmp(execution.providerSHA256,audited)
    error('hnf_eeg_interp:UnauditedSingletonShape', ...
        ['This eeg_interp revision contains the Octave singleton Legendre ' ...
        'shape defect but differs from the audited EEGLAB 2026.1.0 source. ' ...
        'Install a corrected EEGLAB version or request validation of source ' ...
        'SHA-256 %s. Do not change interpolation methods to hide this error.'], ...
        execution.providerSHA256);
end
execution.adapterApplied=true;
execution.adapter='Octave singleton spherical Legendre shape correction';
execution.sourceExpression=affected;
execution.executionExpression='reshape(L(1,:,:),size(EI))';
EEG=singleton(EEG,targets,method);
end

function count=missing_count(EEG,targets)
if isstruct(targets) && isfield(targets,'labels') && ...
        isfield(EEG,'chanlocs') && isfield(EEG.chanlocs,'labels')
    count=numel(setdiff({targets.labels},{EEG.chanlocs.labels}));
elseif isnumeric(targets) || iscell(targets)
    count=numel(targets);
else
    count=NaN;
end
end

function EEG=singleton(EEG,targets,method)
% Preserve the installed vendor's channel ordering and removal bookkeeping.
if isstruct(targets)
    fields=fieldnames(targets);
    targets=rmfield(targets,fields(~ismember(fields,fieldnames(EEG.chanlocs))));
    targetLabels={targets.labels}; sourceLabels={EEG.chanlocs.labels};
    [present,locations]=ismember(sourceLabels,targetLabels);
    if ~all(present) || numel(unique(targetLabels))~=numel(targetLabels)
        error('hnf_eeg_interp:SingletonMontage', ...
            'Singleton compatibility requires a unique full target montage containing every existing channel.');
    end
    [origood,order]=sort(locations);
    bad=find(~ismember(targetLabels,sourceLabels));
    EEG.data=EEG.data(order,:,:);
    if ~isempty(EEG.icasphere)
        [~,inverse]=sort(order);
        EEG.icachansind=origood(inverse(EEG.icachansind));
        EEG.chaninfo.icachansind=EEG.icachansind;
    end
    EEG.chanlocs=targets;
else
    if iscell(targets), targets=eeg_chaninds(EEG,targets); end
    bad=targets; origood=setdiff(1:EEG.nbchan,bad);
    locations=EEG.chanlocs;
    EEG=pop_select(EEG,'nochannel',bad);
    EEG.chanlocs=locations;
end
located=find(~cellfun('isempty',{EEG.chanlocs.theta}));
good=origood(ismember(origood,located));
bad=intersect(bad,located);
if numel(bad)~=1
    error('hnf_eeg_interp:SingletonGeometry', ...
        'The singleton target must have complete, nonempty interpolation coordinates.');
end
datachans=find(ismember(origood,good));
goodxyz=coordinates(EEG.chanlocs(good)); badxyz=coordinates(EEG.chanlocs(bad));
if strcmpi(method,'spherical'), params=[0 4 7];
elseif strcmpi(method,'sphericalKang'), params=[1e-8 3 50];
else, params=[1e-5 4 500]; end
values=reshape(EEG.data(datachans,:,:),numel(datachans),EEG.pnts*EEG.trials);
electrode=kernel(goodxyz,goodxyz,params);
evaluation=kernel(badxyz,goodxyz,params);
meanvalues=mean(values);
values=values-repmat(meanvalues,[size(values,1) 1]);
values=[values;zeros(1,size(values,2))];
coefficients=pinv([electrode+eye(size(electrode))*params(1); ...
    ones(1,length(electrode))])*values;
badvalues=zeros(1,size(values,2));
badvalues(1,:)=sum(coefficients.*repmat(evaluation(1,:)',[1 size(coefficients,2)]));
badvalues=badvalues+repmat(meanvalues,[size(badvalues,1) 1]);
output=zeros(numel(EEG.chanlocs),EEG.pnts,EEG.trials);
output(origood,:,:)=EEG.data;
output(bad,:,:)=reshape(badvalues,1,EEG.pnts,EEG.trials);
EEG.data=output; EEG.nbchan=size(output,1);
EEG=eeg_checkset(EEG);
end

function xyz=coordinates(locations)
xyz=[[locations.X]' [locations.Y]' [locations.Z]'];
radius=sqrt(xyz(:,1).^2+xyz(:,2).^2+xyz(:,3).^2);
xyz=xyz./repmat(radius,1,3);
end

function g=kernel(targets,donors,params)
% Same EEGLAB expressions and summation order; only the slice shape changes.
count=size(donors,1); rows=size(targets,1);
EI=ones(rows,count)-sqrt( ...
    (repmat(targets(:,1),1,count)-repmat(donors(:,1)',rows,1)).^2+ ...
    (repmat(targets(:,2),1,count)-repmat(donors(:,2)',rows,1)).^2+ ...
    (repmat(targets(:,3),1,count)-repmat(donors(:,3)',rows,1)).^2);
g=zeros(rows,count);
for n=1:params(3)
    for column=1:size(EI,2)
        polynomial=legendre(n,EI(:,column));
        if column==1, L=zeros([size(polynomial) size(EI,2)]); end
        L(:,:,column)=polynomial;
    end
    g=g+((2*n+1)/(n^params(2)*(n+1)^params(2)))*reshape(L(1,:,:),size(EI));
end
g=g/(4*pi);
end

% The spherical equations and channel bookkeeping above are derived from
% EEGLAB eeg_interp.m, Copyright (C) Arnaud Delorme, CERCO, 2006,
% arno@salk.edu. Its redistribution terms apply to that derived portion:
%
% Redistribution and use in source and binary forms, with or without
% modification, are permitted provided that the following conditions are met:
% 1. Redistributions of source code must retain the above copyright notice,
%    this list of conditions and the following disclaimer.
% 2. Redistributions in binary form must reproduce the above copyright
%    notice, this list of conditions and the following disclaimer in the
%    documentation and/or other materials provided with the distribution.
% THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
% AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
% IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
% ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
% LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
% CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
% SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
% INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
% CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
% ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
% POSSIBILITY OF SUCH DAMAGE.
