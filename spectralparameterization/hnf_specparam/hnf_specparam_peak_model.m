function model = hnf_specparam_peak_model(freqs, peakParams, varargin)
% HNF_SPECPARAM_PEAK_MODEL Evaluate all fitted peaks in one vectorized pass.
%
% freqs supplies the Hz grid. Each peak row is [center Hz,height in log10
% power,width Hz]. Return a double row vector across frequencies. No peaks
% produce an all-zero row.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.

[args, inputCount, arithmeticGuard] = hnf_arithmetic_arguments(varargin,2,1); %#ok<NASGU>
peakType = args{1};
if inputCount < 3, peakType = 'gaussian'; end
freqRow = double(freqs(:).');

if isempty(peakParams)
    model = zeros(size(freqRow));
    return
end

peakParams = double(peakParams);

if size(peakParams, 2) ~= 3
    peakParams = reshape(peakParams, [], 3);
end

centers = peakParams(:, 1);
heights = peakParams(:, 2);
widths = peakParams(:, 3);

weightedBasis = hnf_peak_values(freqRow,centers,heights,widths,peakType);
model = sum(weightedBasis, 1);

end
