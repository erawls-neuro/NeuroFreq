function [seconds,cpuSeconds,evidence,sizes]=nf_compute_estimate(rows,id,precision,dims)
% NF_COMPUTE_ESTIMATE  Estimate comparable host-to-host GEMM and CPU times.
% dims=[M N K]. Use a measured shape exactly, or interpolate in work between
% two passing fixtures with similar *ordered* aspect ratios. M and K are not
% interchangeable. No extrapolation or estimates from disqualified precisions.
seconds=NaN; cpuSeconds=NaN; sizes=[]; evidence='No comparable measured shape.';
required={'id','precision','operation','dims','family','correct','seconds','cpuSeconds','work'};
if isempty(rows) || ~all(isfield(rows,required)) || numel(dims)~=3 || any(~isfinite(dims) | dims<=0)
    return
end
rows=rows(strcmp(id,{rows.id}) & strcmp(precision,{rows.precision}) & strcmp('gemm',{rows.operation}));
if isempty(rows) || any(~[rows.correct]), return; end
work=prod(dims);
dims=reshape(dims,1,3);
best=Inf;
for families=unique({rows.family})
    group=rows(strcmp({rows.family},families{1}));
    % Extra site shapes establish only the exact workload supplied by the
    % practitioner. Standard shape families have several measured scales.
    if strncmp(families{1},'site-',5) && ~isequal(group(1).dims,dims), continue; end
    [x,idx]=sort([group.work]); group=group(idx);
    nearest=find(x==work,1);
    if ~isempty(nearest)
        lower=nearest; upper=nearest;
    else
        lower=find(x<work,1,'last'); upper=find(x>work,1,'first');
        if isempty(lower) || isempty(upper), continue; end
    end
    % Compare ratios after scaling each shape to the requested volume. The
    % bound prevents, e.g., choosing a square GEMM estimate for a tall EEG panel.
    reference=group(lower).dims*(work/x(lower))^(1/3);
    distance=max(abs(log(dims./reference)));
    if distance>log(1.35) || distance>=best, continue; end
    a=group(lower); b=group(upper);
    if any(~isfinite([a.seconds,b.seconds,a.cpuSeconds,b.cpuSeconds])) || ...
            min([a.seconds,b.seconds,a.cpuSeconds,b.cpuSeconds])<=0, continue; end
    if lower==upper
        weight=0; detail='Measured host-to-host GEMM at comparable dimensions.';
    else
        weight=(work-x(lower))/(x(upper)-x(lower)); detail='Interpolated between measured GEMMs at similar aspect ratios.';
    end
    seconds=(1-weight)*a.seconds+weight*b.seconds;
    cpuSeconds=(1-weight)*a.cpuSeconds+weight*b.cpuSeconds;
    sizes=unique([x(lower),x(upper)]); evidence=detail; best=distance;
end
end
