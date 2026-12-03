function data = hnf_ica_center(data,varargin)
% Input rows are channels, columns are time observations. The robust dense-
% CPU path bounds working storage to one channel while computing the
% temporal mean. Standard arithmetic uses the host mean.
% HNF_ICA_CENTER Remove the temporal mean from each row of an ICA recording.
% Append 'arithmetic','standard' to use conventional arithmetic in this call and its helpers.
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
