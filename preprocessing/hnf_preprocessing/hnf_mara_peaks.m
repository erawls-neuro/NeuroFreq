function [peaks, locations, widths, prominence] = hnf_mara_peaks(y, x, varargin)
% MARA uses signed, finite spectra, sorted coordinates and half-prominence widths.
% Append 'arithmetic','standard' to use conventional arithmetic in this call and its helpers.
%
% Return peak locations and widths in x-axis units, and peak height and prominence in
% signal units. The Octave path evaluates prominence on signed data.

[~, ~, arithmeticGuard, robust] = hnf_arithmetic_arguments(varargin,2,0); %#ok<NASGU>
if ~exist('OCTAVE_VERSION','builtin')
    [peaks,locations,widths,prominence] = findpeaks(y,x);
    return
end
% Use the first sample of a flat maximum. Endpoints cannot be peaks.
starts = [1 find(diff(y)~=0)+1];
levels = y(starts);
at = find(levels(2:end-1)>levels(1:end-2) & levels(2:end-1)>levels(3:end))+1;
idx = starts(at);
peaks = y(idx);
locations = x(idx);
widths = zeros(size(peaks));
prominence = zeros(size(peaks));
for k = 1:numel(idx)
    i = idx(k);
    % Extend horizontally until a higher sample or the edge on each side.
    left = find(y(1:i)>y(i),1,'last');
    right = find(y(i:end)>y(i),1)+i-1;
    if isempty(left), left = 1; end
    if isempty(right), right = numel(y); end
    floorLevel = max(min(y(left:i)),min(y(i:right)));
    prominence(k) = y(i)-floorLevel;
    if robust
        % Express heights relative to the floor in power-of-two scaled units.
        % The midpoint need not round to a distinct absolute spectrum value.
        [~,exponent] = log2(max(abs([y(i) floorLevel])));
        level = pow2(y(left:right),-exponent)-pow2(floorLevel,-exponent);
        localPeak = i-left+1;
        half = level(localPeak)/2;
        a = find(level(1:localPeak-1)<=half,1,'last');
        b = localPeak+find(level(localPeak+1:end)<=half,1);
        % Measure from the upper adjacent sample; an extremely deep trough
        % can have unrepresentably negative scaled height on the opposite side.
        wLeft = (level(a+1)-half)/(level(a+1)-level(a));
        wRight = (level(b-1)-half)/(level(b-1)-level(b));
        xLeft = hnf_roblerp(x(left+a),x(left+a-1),wLeft);
        xRight = hnf_roblerp(x(left+b-2),x(left+b-1),wRight);
    else
        half = (y(i)+floorLevel)/2;
        a = find(y(1:i)<=half,1,'last');
        b = find(y(i:end)<=half,1)+i-1;
        xLeft = x(a)+(half-y(a))/(y(a+1)-y(a))*(x(a+1)-x(a));
        xRight = x(b)+(half-y(b))/(y(b-1)-y(b))*(x(b-1)-x(b));
    end
    widths(k) = xRight-xLeft;
end
end
