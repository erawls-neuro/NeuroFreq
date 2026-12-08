function Results = hnf_ept_TFCE_onesample_par(data1, data2, chanlocs, varargin)
%
% ATTENTION: THIS FUNCTION IS NOT THE ORIGINAL ept_TFCE.m
% IT HAS BEEN MODIFIED BY ERIC RAWLS 2023.
% MANY ELEMENTS OF THE CODE WERE DELETED FOR THE NEUROFREQ USE CASE.
%
% ORIGINAL DOCUMENTATION FOLLOWS:
%
% ========================================================================
%
% EEG Permutation Test (egt) using Threshold-Free Cluster Enhancement
% Copyright(C) 2012  Armand Mensen (14.12.2010)
%
% [Description]
% This tests initially computes a T-Value for each channel and sample
% These values are then enhanced or reduced depending on the size of
% the T-value and the size of the cluster the channel belongs to at
% various thresholds...
%
% TFCE is essentially the sum of the clusters to the power of 0.5 multiplied
% by the height of the current threshold squared
%
% [Input]
% Participant data should be organised into two factors
%     e.g. Dataset 1 is controls while Dataset 2 is patients
% Electrode locations file created using eeglab is required to
% calculate channel neighbours
%
% Analysis Types
% o = one-sample T-test
%
% data1 should be a "Participants x Channels x Samples" or a
%  "Participants x Channels x Frequencies X Samples" variable
% - Channels must be in the same order as the corresponding electrodes file
% - Samples should be in chronological order
% data2 must be a tensor of null H0 values with the same dimensions as data1.
% ElecFile is not required. If not specified, must specify flag_ft = 1
%
%


%defaults
% 'arithmetic','standard' (top-level default) or 'arithmetic','robust' selects the arithmetic for this call.
[varargin, arithmeticGuard, useRobust] = hnf_arithmetic_scope(varargin); %#ok<ASGLU>
E_H        = [0.66 2]; % default parameters of E and H
nPerm      = 1000; % default number of permutations
flag_ft    = 0;
ChN = [];

% check for data
if nargin < 2
    error('at least data are required');
end

%process args
for i = 1:2:length(varargin)
    Param = varargin{i};
    Value = varargin{i+1};
    if ~ischar(Param)
        error('Flag arguments must be strings')
    end
    Param = lower(Param);
    switch Param
        case 'e_h'
            E_H         = Value;
        case 'nperm'
            nPerm       = Value;
        case 'flag_ft'
            flag_ft     = Value;
        case 'chn'
            ChN         = Value;
        otherwise
            display (['Unknown parameter setting: ' Param])
    end
end

%set things
Data{1} = double(data1);
Data{2} = double(data2);
e_loc = chanlocs;

%get info
nA   = size(Data{1},1);
nCh  = size(Data{1},2);
if nA < 2
    error('NeuroFreq:TooFewObservations', 'A one-sample test requires at least two observations.');
end

% Check Location File for Number of Channels
if ~flag_ft
    if ~isequal(nCh, length(e_loc))
        error ('Number of channels in data does not equal that of locations file')
    end
end
tic; % Start the timer for the entire analysis

% Calculate the channels neighbours... using the modified version ChN2
if ~flag_ft && isempty(ChN)
    disp('calculating channel neighbours')
    if nCh == 1, ChN = 1; else, ChN = ept_ChN2(e_loc); end
end

% Create all variables in loop at their maximum size to increase performance
maxTFCE = zeros(nPerm,1);




















% Calculate the actual T values of all data
disp('calculating actual differences')
% Calculate T-values
D = Data{1}-Data{2};
if useRobust && any(isinf(D(:))) && all(isfinite(Data{1}(:))) && all(isfinite(Data{2}(:)))
    % Opposite-sign finite extremes can overflow the contrast itself.
    D = (Data{1}./2) - (Data{2}./2);
    % Restore valid columns, including any subnormal-valued contrasts.
    raw = Data{1}-Data{2};
    finite = all(isfinite(raw),1);
    D(:,finite) = raw(:,finite);
end
% MATLAB draws every sign. The optional kernel fuses signed sample
% reads and the two passes for t, avoiding a full copy at every draw.
useNative = useRobust && numel(D) >= 1024 && isreal(D) && ~issparse(D) && ...
    exist('hnf_mex_available','file') == 2 && hnf_mex_available('hnf_permuted_t_mex');
% Workers have independent MATLAB search paths and persistent state.
% Send the approved filename; a worker with a different or missing MEX
% computes the very same random assignment using the MATLAB formula.
workerMex = '';
if useNative, workerMex = which('hnf_permuted_t_mex'); end
T_Obs = squeeze(hnf_permuted_t_map(D, ones(nA,1), useNative));
% check for zero T-values (will crash TFCE)
% TFCE transformation...
TFCE_Obs = hnf_tfce_transformation(T_Obs,ChN,E_H,flag_ft);

% Calculating the T value and TFCE of each different permutation
disp('calculating permutations...');
parfor i   = 1:nPerm      
    % One independent sign per observation, shared by every spatial sample.
    SignSwitch = 2 * (rand(nA,1) >= 0.5) - 1;
    T_Perm = hnf_permuted_t_map(D, SignSwitch, workerMex,'arithmetic',hnf_arithmetic_name(useRobust));
    T_Perm = squeeze(T_Perm);
    % TFCE transformation...
    TFCE_Perm = hnf_tfce_transformation(T_Perm,ChN,E_H,flag_ft,'arithmetic',hnf_arithmetic_name(useRobust));
    % stores the maximum absolute value
    maxTFCE(i) = max(abs(TFCE_Perm(:)));
end









P_Values = hnf_tfce_pvalues(TFCE_Obs, maxTFCE);

%output
Results.Obs                 = T_Obs;
Results.TFCE_Obs            = TFCE_Obs;
Results.maxTFCE             = sort(maxTFCE);
Results.P_Values            = P_Values;
%
toc
[min_P, idx] = min(Results.P_Values(:));
[Ch, S]      = ind2sub(size(Results.P_Values),idx);
max_Obs      = Results.Obs(idx);

display(['Peak significance found at channel ', num2str(Ch), ' at sample ', num2str(S), ': T(', num2str(size(Data{1},1)-1), ') = ', num2str(max_Obs), ', p = ', num2str(min_P)]);













end