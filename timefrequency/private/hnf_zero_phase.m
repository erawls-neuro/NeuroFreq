function y = hnf_zero_phase(sos, gain, pad, x, varargin)
% Forward-backward filtering in second-order sections. Column boundaries
% are epoch boundaries. Reflect each end once, as in direct-form filtfilt.
% A high-order transfer polynomial can become unstable even for a perfectly
% stable narrowband filter, notably at low EEG frequencies and high Fs.
%
% sos has one row [b0 b1 b2 a0 a1 a2] per section and gain is the overall
% filter gain. pad counts reflected samples per end. Return the original
% time-by-trace shape, or report a short epoch when reflection cannot be
% formed.
% Select 'arithmetic','robust' or 'arithmetic','standard'. Nested calls inherit
% the selection. A top-level call defaults to 'robust'.
if ~isempty(varargin)
    [~, ~, arithmeticGuard] = hnf_arithmetic_arguments(varargin,4,0); %#ok<NASGU>
end
if size(x,1) <= pad
    error('NeuroFreq:ShortFilterEpoch', ...
        'A %d-sample epoch needs more than %d samples for this filter order.',size(x,1),pad);
end
% Distribute the scalar gain over the cascade so early intermediate sections
% do not amplify a long low-frequency trace before a tiny final gain.
if hnf_arithmetic_enabled()
    sos(:,1:3) = sos(:,1:3)*abs(gain)^(1/size(sos,1));
    sos(1,1:3) = sign(gain)*sos(1,1:3);
else
    sos(1,1:3) = gain*sos(1,1:3);
end
if isa(x,'double') && isa(sos,'double') && isreal(sos) && ~issparse(x) && hnf_mex_available('hnf_sosfiltfilt_mex')
    try
        y = hnf_sosfiltfilt_mex(sos,double(pad),x);
        return
    catch err
        if ~hnf_mex_load_error(err), rethrow(err); end
    end
end
x = [bsxfun(@minus,2*x(1,:),x(pad+1:-1:2,:)); x; ...
    bsxfun(@minus,2*x(end,:),x(end-1:-1:end-pad,:))];
for direction = 1:2
    for section = 1:size(sos,1)
        b = sos(section,1:3)/sos(section,4);
        a = sos(section,4:6)/sos(section,4);
        % Constant-input steady-state delay values for a transposed
        % direct-form II biquad, scaled by the first sample of each trace.
        dc = sum(b)/sum(a);
        zi = [dc-b(1); b(3)-a(3)*dc]*x(1,:);
        x = filter(b,a,x,zi,1);
    end
    x = flipud(x);
end
y = x(pad+1:end-pad,:);
end
