function data = hnf_ica_center(data,varargin)
% HNF_ICA_CENTER Remove the temporal mean from each row of an ICA recording.
% The top-level default is 'arithmetic','standard'. Pass 'arithmetic','robust' to opt in for this call and its helpers.
[~,~,arithmeticGuard,robust] = hnf_arithmetic_arguments(varargin,1,0); %#ok<ASGLU>
if robust && isfloat(data) && ~issparse(data) && ~isa(data,'gpuArray')
    % A recording may span hours. Bound temporary reduction storage to a channel.
    for channel = 1:size(data,1)
        row = data(channel,:);
        data(channel,:) = row - hnf_robmean(row,2,'includenan');
    end
else
    data = data-mean(data,2);
end
end
