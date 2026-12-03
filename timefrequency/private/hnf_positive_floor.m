function values = hnf_positive_floor(values, varargin)
% Replace negative/zero RID values using the smallest positive value in
% the same sensor/trial. A silent epoch has exactly zero power.
%
% Input and output have axes sensor x frequency x time x trial. Nonpositive
% samples are replaced within each map. NaN entries retain their
% missing-value status.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,1,0); %#ok<NASGU>
end
for trial = 1:size(values,4)
    for sensor = 1:size(values,1)
        surface = values(sensor,:,:,trial);
        floorValue = min(surface(surface > 0));
        if isempty(floorValue), floorValue = 0; end
        surface(surface < floorValue) = floorValue;
        values(sensor,:,:,trial) = surface;
    end
end
end
