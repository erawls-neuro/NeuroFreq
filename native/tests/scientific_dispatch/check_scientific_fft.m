function check_scientific_fft(id)
% CHECK_SCIENTIFIC_FFT  Compare a public Morlet result on two execution routes.
% Call with a real FFT provider ID in a disposable, initialized test profile.
% The calling integration test should already have opted into FFTs and ranked
% its genuinely qualified [length batch stride inputLength]=[256 8 8 256]
% single-precision complex inverse FFT ahead of CPU. This routine does not
% change timings, device preferences, environment, or scientific parameters.
% The eight channels have different phases. When Hilbert was also qualified
% and ranked first for 256-by-8 traces, compare that composite through NF's
% filter–Hilbert analysis using the all-pass band.
t = (0:127)/64;
x = single(sin(2*pi*8*t+(1:8)'*.261) + .23*cos(2*pi*13*t+(1:8)'*.563));
% Choose cycles, sampling rate and epoch length exactly as nf_dcwt does.
% Its zero-padded FFT length is 256, with time on axis 2 after 8 channels.
probe = complex(zeros(8,256,'single'),reshape(single(cos(1:2048)),8,256));
chosen = nf_compute('plan','ifft',probe,[],2);
assert(strcmp(chosen.id,id),'Expected %s inverse FFT, received %s: %s',id,chosen.id,chosen.reason);
for mode = {'robust','standard'}
    reference = nf_dcwt(x,64,8,3,0,'cpu','arithmetic',mode{1});
    actual = nf_dcwt(x,64,8,3,0,'auto','arithmetic',mode{1});
    assert(strcmp(reference.executionEnvironment,'cpu'));
    assert(strcmp(actual.executionEnvironment,'gpu'),'Morlet computation did not use a vendor FFT.');
    % Compare complex coefficients, including phase and normalization, while
    % avoiding the branch cut of atan2 and undefined phase at zero amplitude.
    observed = sqrt(actual.power).*exp(1i*actual.phase);
    expected = sqrt(reference.power).*exp(1i*reference.phase);
    assert(isequal(size(observed),size(expected)) && isequal(actual.times,reference.times));
    assert(max(abs(observed(:)-expected(:))) <= 128*eps('single')*max(abs(expected(:))));
end
fprintf('PASS %s in nf_dcwt under both arithmetic modes; CPU pin, phase, gain and channel order.\n',id);
if nf_compute('enabled','hilbert')
    t=(0:255)'/64;
    traces=single(cos(2*pi*7*t+(1:8)*.13)+.19*sin(2*pi*12*t+(1:8)*.41));
    [z,hilbertRoute]=nf_compute('hilbert',traces);
    assert(strcmp(hilbertRoute.id,id),'Expected %s Hilbert, received %s: %s',id,hilbertRoute.id,hilbertRoute.reason);
    host=hilbert(traces);
    assert(max(abs(z(:)-host(:)))<96*eps('single'));
    fprintf('PASS %s end-to-end single-precision analytic signal.\n',id);
    % nf_filterhilbert uses double traces, even when input data are single.
    % Run this check only when FP64 on that same provider genuinely qualified.
    traces=double(traces);
    chosen=nf_compute('plan','hilbert',traces);
    if strcmp(chosen.id,id)
        % Width extends across DC and Nyquist. The all-pass band passes these
        % traces unchanged to the calibrated analytic-signal operation.
        tf=nf_filterhilbert(traces.',64,16,64,2,0);
        observed=reshape(sqrt(tf.power).*exp(1i*tf.phase),8,256).';
        host=hilbert(traces);
        assert(max(abs(observed(:)-host(:)))<128*eps);
        fprintf('PASS %s double-precision filter-Hilbert analysis phase and power.\n',id);
    end
end
end
