function [gateway,key,detail]=nf_vendor_gateway(action,root,profile,installed)
% NF_VENDOR_GATEWAY  Bind the optional MEX gateway to a verified build receipt.
% [fn,key,detail]=nf_vendor_gateway('prepare',root,profile,installed) checks
% the complete vendor sources against the release manifest, builds/reuses an
% interpreter-specific generation and captures its function handle. The same
% cache is used by nf_install and nf_init. A missing compiler, native-off or
% an unusable generation returns an empty handle and a diagnostic.
% [fn,key]=nf_vendor_gateway('current') retrieves the selected generation.
% The source and binary SHA-256 records are independent of runtime library
% versions. Each participating adapter reports its loaded library separately.
persistent selected binary digest
gateway=[]; key=''; detail='';
if nargin==0 || isstruct(action) || strcmp(action,'current')
    if isempty(selected), return; end
    try
        if ~isfile(binary) || ~strcmp(binary,nf_canonical(binary)) || ...
                ~strcmp(nf_native_digest({binary},'NF binary v1'),digest)
            selected=[]; detail='Verified GPU gateway binary changed.'; return
        end
        gateway=selected; key=['nf-vendor-math-v2/' digest];
    catch problem
        selected=[]; detail=problem.message;
    end
    return
end
if strcmp(action,'clear'), selected=[]; binary=''; digest=''; return; end
if ~strcmp(action,'prepare') || nargin<3
    error('NeuroFreq:VendorGateway','Use current, clear, or prepare with a root and profile.');
end
previous=selected;previousBinary=binary;previousDigest=digest;
selected=[];binary='';digest='';
try
    if nargin<4 || isempty(installed)
        providers=nf_runtime_config(root);
        installed=[];
        if isfield(providers,'native'), installed=providers.native; end
    end
    if isstruct(installed) && isfield(installed,'mode') && strcmp(installed.mode,'off')
        detail='Native builds disabled by installation policy.'; return
    end
    source=fullfile('native','vendor','hnf_vendor_gpu_mex.cpp');
    [paths,hashes]=nf_read_release_manifest(root);
    manifest=struct('paths',{paths},'hashes',{hashes});
    detail=nf_native_release_inputs(fullfile(root,'native','vendor'),source,manifest);
    if ~isempty(detail), return; end
    name='hnf_vendor_gpu_mex';
    [report,~,allowed]=nf_deploy_native(root,profile,installed,{},false,true,{name});
    if ~isfield(allowed,name)
        if ~isempty(report.targets),detail=report.targets(1).detail;
        else,detail='Verified vendor gateway unavailable.';end
        return
    end
    target=allowed.(name); signature=nf_native_digest({target},'NF binary v1');
    if isequal(target,previousBinary) && isequal(signature,previousDigest) && ~isempty(previous)
        selected=previous;
    else
        % A similarly named MEX or m-file elsewhere on path cannot become the
        % compute provider. Bind the exact generation while it is first on path,
        % then restore the caller's path, including when validation fails.
        original=path; restore=onCleanup(@() path(original)); %#ok<NASGU>
        addpath(fileparts(target),'-begin'); rehash;
        if ~strcmp(which(name),target),detail='Vendor gateway shadowed by another function.';return;end
        fn=str2func(name); info=functions(fn);
        % Octave reports an empty functions(...).file for a MEX symbol. Its
        % resolved which path above and successful ABI call identify the loader.
        if ~isempty(info.file) && ~strcmp(nf_canonical(info.file),target)
            detail='Function handle resolved outside the verified generation.';return
        end
        if ~strcmp(fn('abi'),'nf-vendor-math-v2'),detail='Unsupported vendor gateway ABI.';return;end
        selected=fn;
    end
    binary=target; digest=signature; gateway=selected;key=['nf-vendor-math-v2/' digest]; detail='';
catch problem
    selected=[]; detail=problem.message;
end
end
