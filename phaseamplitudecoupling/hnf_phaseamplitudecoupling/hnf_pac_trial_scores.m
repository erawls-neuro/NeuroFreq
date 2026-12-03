function PAC = hnf_pac_trial_scores(phas,pow,phaseCh,ampCh,nperm,metric,nbin,useMex,cross,varargin)
% HNF_PAC_TRIAL_SCORES    Compute a time-domain coupling score per trial.
% Each estimator uses the same observed and time-shifted data. With nperm=0
% the result contains raw MI (nbin phase bins) or MVL. Otherwise it holds
% the observed score relative to the surrogate distribution. Cross-channel
% estimates have axes phase channel, amplitude channel, low frequency, high
% frequency, trial. Within-channel estimates have one channel axis. Preserve
% the historical loop order so a seeded RNG assigns the same shifts.
% A direct caller can override inherited 'arithmetic' with 'robust' or
% 'standard'. Public wrappers normally establish the mode once per call.
if ~isempty(varargin)
    [~,~,arithmeticGuard] = hnf_arithmetic_arguments(varargin,9,0); %#ok<NASGU>
end
[phaseCh,ampCh,loF,hiF,nt,nr] = hnf_pac_grid(phas,pow,phaseCh,ampCh,~cross);
if cross
    PAC = zeros(numel(phaseCh),numel(ampCh),loF,hiF,nr);
    for p = 1:numel(phaseCh)
        for a = 1:numel(ampCh)
            for l = 1:loF
                angles = reshape(phas(phaseCh(p),l,:,:),[nt,1,nr]);
                for h = 1:hiF
                    weights = reshape(pow(ampCh(a),h,:,:),[nt,1,nr]);
                    PAC(p,a,l,h,:) = reshape(score(angles,weights),[1,1,1,1,nr]);
                end
            end
        end
    end
else
    nc = numel(phaseCh);
    PAC = zeros(nc,loF,hiF,nr);
    fprintf(1,'%s progress: %3d%%',upper(metric),0);
    for l = 1:loF
        angles = reshape(nf_compute('permute',phas(:,l,:,:),[3,1,4,2]),[nt,nc,nr]);
        for h = 1:hiF
            weights = reshape(nf_compute('permute',pow(:,h,:,:),[3,1,4,2]),[nt,nc,nr]);
            PAC(:,l,h,:) = reshape(score(angles,weights),[nc,1,1,nr]);
        end
        fprintf(1,'\b\b\b\b%3.0f%%',100*(l/loF));
    end
    fprintf(1,'\n');
end

    function values = score(angles,weights)
        % Angles and weights are time x channel x trial. Each column is a
        % separate sample series. Preserve singleton channels for surrogates.
        if strcmp(metric,'mi')
            observed = hnf_mi_kernel(angles,weights,nbin,useMex);
        else
            observed = hnf_mvl_kernel(angles,weights,useMex);
        end
        values = reshape(observed,[size(angles,2),nr]);
        if nperm>0
            values = hnf_pac_permutation_z(angles,weights,values,nperm,metric,nbin,useMex,cross);
        end
    end
end
