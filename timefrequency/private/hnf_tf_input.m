function data = hnf_tf_input(data, Fs, varargin)
% A vector represents one sensor; a matrix is sensors x time. Trials always
% occupy dimension 3 and must never share a filter or convolution boundary.
%
% Fs must be finite and positive. Reject sparse data, extra axes, or records
% with fewer than two samples. Integer inputs become floating point. Inputs resident on a
% MATLAB device are gathered once before selecting scientific operations.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,0); %#ok<NASGU>
end
if isa(data,'gpuArray'), data = gather(data); end
validateattributes(data, {'numeric'}, {'nonempty','nonsparse'});
validateattributes(Fs, {'numeric'}, {'real','scalar','finite','positive'});
if isvector(data)
    data = reshape(data, 1, []);
end
if ndims(data) > 3 || size(data,2) < 2
    error('NeuroFreq:InvalidTFData', 'Expected sensors x at least two samples x trials.');
end
% FFTs and filters take floating-point inputs; conversion also prevents
% saturation when multiplying integer EEG values by a taper.
if ~isfloat(data)
    data = double(data);
elseif hnf_arithmetic_enabled() && isa(data,'single')
    % FFT butterfly sums can reach N times the input amplitude before the
    % transform normalization. Preserve representable double power there.
    limit = realmax('single')/(2*size(data,2));
    if max(abs(data(:))) > limit
        data = double(data);
    end
end
end
