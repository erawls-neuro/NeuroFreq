function [native,rows] = nf_native_build(root,mode,cache,wanted,excluded,manifest)
% Build only NF's named entry points in the two source directories below.
% Vendor packages manage their own binaries. An unsuccessful target leaves
% its MATLAB implementation available and never promotes a partial build.
%
% The native record links binary generations to exact source and toolchain inputs.
% Rows give the installer a per-target explanation when compilation is unavailable.
native = struct('abi',nf_native_abi(),'mode',mode,'targets',struct([]));
rows = cell(0,3);
if nargin<3 || isempty(cache), cache = fullfile(root,'dependencies','_nf_local','native'); end
if nargin<5, excluded={}; end
if nargin<6, manifest=[]; end
toolchains = struct();
sources=nf_native_sources(root);
for j=1:numel(sources)
    name=sources(j).name;
    if nargin>=4 && ~any(strcmp(name,wanted)), continue; end
    [folder,~,ext] = fileparts(sources(j).source);
    filename=[name ext];
    status = 'skipped'; detail = 'MATLAB implementation selected.';
    if strcmp(mode,'auto')
        try
            family = ext(2:end);
            if ~isfield(toolchains,family)
                toolchains.(family) = compiler_info(family);
            end
            tool = toolchains.(family);
            if ~isempty(tool.problem), error('NeuroFreq:NativeCompiler','%s',tool.problem); end
            [record,status] = install_one(root,folder,filename,cache,native.abi,tool.signature,excluded,manifest);
            if ~isempty(native.targets) && any(strcmp({native.targets.name},name))
                error('NeuroFreq:NativeName','Duplicate MEX entry point %s.',name);
            end
            native.targets(end+1) = record;
            detail = record.binary;
        catch err
            status = 'fallback'; detail = err.message;
        end
    end
    fprintf('  %s: %s. %s\n',name,status,detail);
    rows(end+1,:) = {name,status,detail}; %#ok<AGROW>
end
end

function info = compiler_info(family)
% Record selected compiler and actual optimization/ABI options. Reusing a
% binary for the same interpreter does not require checking out a license.
%
% Return the selected compiler identity and options that affect reuse of native
% artifacts for this runtime family.
info = struct('signature','','problem','');
try
    if exist('OCTAVE_VERSION','builtin')
        if strcmp(family,'cu')
            error('Octave CUDA builds are unavailable.');
        end
        vars = {'CC','CXX','CPPFLAGS','CFLAGS','CXXFLAGS','LDFLAGS','DL_LDFLAGS'};
        values = cell(size(vars));
        for i=1:numel(vars)
            [values{i},status] = mkoctfile('-p',vars{i});
            if status~=0, error('Could not identify the Octave native toolchain.'); end
        end
        % The compiler used to build Octave and its development headers is
        % part of the ABI. Commands/flags can be overridden by its environment.
        compilerIndex = 1 + strcmp(family,'cpp');
        compiler = values{compilerIndex};
        % Ask a simple compiler executable directly (no shell evaluation).
        % Also keep the full mkoctfile configuration for wrapped compilers.
        info.signature = strjoin([{'mkoctfile --mex -O',compiler_banner(compiler)},values],'|');
    else
        language = 'C';
        if ~strcmp(family,'c'), language='C++'; end
        compiler = mex.getCompilerConfigurations(language,'Selected');
        if isempty(compiler)
            error('No selected %s compiler. Configure one with mex -setup %s.',language,language);
        end
        signature = {compiler.Name, compiler.Version, compiler.Location, compiler.LinkerName, ...
            compiler.LinkerVersion, '-O -R2018a'};
        if isfile(compiler.MexOpt)
            signature{end+1} = nf_native_digest({compiler.MexOpt},'mex options');
        end
        % Version and Location may be empty on Unix. Capture the configured
        % command, its flags, and the compiler's own version where available.
        details = compiler.Details;
        signature{end+1} = evalc('disp(details)');
        if isunix && isprop(details,'CompilerExecutable')
            signature{end+1} = compiler_banner(details.CompilerExecutable);
        end
        vars = {'CC','CXX','CFLAGS','CXXFLAGS','LDFLAGS','COMPFLAGS','LINKFLAGS', ...
            'NVCCFLAGS','MW_NVCC_PATH','CUDA_PATH'};
        signature = [signature,cellfun(@getenv,vars,'UniformOutput',false)];
        if strcmp(family,'cu')
            if isempty(which('mexcuda'))
                error('mexcuda is unavailable for this MATLAB installation.');
            end
            % MATLAB ships nvcc with the release recorded in the ABI. When
            % a separate toolkit is selected, include its compiler version.
            override = getenv('MW_NVCC_PATH');
            if ~isempty(override)
                if isfolder(override), override = fullfile(override,'nvcc'); end
                signature{end+1} = compiler_banner(override);
            end
        end
        info.signature = strjoin(cellfun(@char,signature,'UniformOutput',false),'|');
    end
catch err
    info.problem = err.message;
end
end

function banner = compiler_banner(executable)
% Ask a simple compiler executable directly. Wrapped shell commands and
% placeholders remain part of the key as text and are never evaluated.
%
% Capture version output from a directly invocable compiler when possible and leave
% unavailable information unclaimed.
banner = char(executable);
if isempty(regexp(banner,'^[A-Za-z0-9_./:+-]+$','once')) && ~isfile(banner)
    return
end
args = javaArray('java.lang.String',2);
args(1) = javaObject('java.lang.String',banner);
args(2) = javaObject('java.lang.String','--version');
process = javaObject('java.lang.ProcessBuilder',args);
child = process.redirectErrorStream(true).start();
reader = javaObject('java.io.BufferedReader',javaObject('java.io.InputStreamReader',child.getInputStream()));
lines = {};
line = reader.readLine();
while ~isempty(line)
    lines{end+1} = char(line); %#ok<AGROW>
    line = reader.readLine();
end
reader.close();
child.waitFor();
banner = strjoin([{banner},lines],' ');
end

function [item,status] = install_one(root,folder,filename,cache,abi,tool,excluded,manifest)
% Check the release inputs, reuse a valid build generation when available or compile
% in a private stage. Return the target receipt and diagnostic status.
source = fullfile(root,folder,filename);
inputs = nf_native_inputs(source);
sourceHash = nf_native_digest(inputs,'NF source v1');
if ~isempty(manifest)
    check_release(fileparts(source),fullfile(folder,filename),manifest);
end
if strcmp(filename,'hnf_vendor_gpu_mex.cpp')
    tool=[tool '|NF vendor MEX build v2, C++11, SDK-free dynamic loading'];
end
key = nf_native_digest({},strjoin({abi,tool,sourceHash},'|'));
[~,name,ext] = fileparts(source);
profileBuild = ~strcmp(cache,fullfile(root,'dependencies','_nf_local','native'));
bin = [name '.' mexext];
item = struct('name',name,'source',fullfile(folder,filename),'sourceHash',sourceHash, ...
    'binary','','binaryHash','');
if ~isfolder(cache)
    [ok,msg] = mkdir(cache);
    if ~ok, error('NeuroFreq:NativeCache','%s',msg); end
end
if ~strcmp(nf_canonical(cache),cache)
    error('NeuroFreq:NativeCache','Native cache resolves outside its intended location.');
end
found = dir(fullfile(cache,[key '-*']));
for i=1:numel(found)
    if ~found(i).isdir, continue; end
    location = fullfile(cache,found(i).name);
    binary = fullfile(location,bin);
    if any(strcmp(binary,excluded)), continue; end
    receipt = fullfile(location,'sha256.txt');
    directory = javaObject('java.io.File',location);
    members = cellstr(directory.list());
    if ~isequal(sort(members(:)),sort({bin;'sha256.txt'})), continue; end
    if ~isfile(binary) || ~isfile(receipt) || ~strcmp(nf_canonical(binary),binary), continue; end
    try
        actual = nf_native_digest({binary},'NF binary v1');
        valid = strcmp(strtrim(fileread(receipt)),actual);
        if profileBuild
            valid = valid && strncmp(found(i).name,[key '-' actual '-'],numel(key)+numel(actual)+2);
        end
    catch
        valid = false;
    end
    if valid
        item.binary = stored_location(binary,root,cache);
        item.binaryHash = actual;
        status = 'cached';
        return
    end
end

stage = tempname(cache);
[ok,msg] = mkdir(stage);
if ~ok, error('NeuroFreq:NativeStage','%s',msg); end
cleanup = onCleanup(@() remove_stage(stage)); %#ok<NASGU>
% Compile from an isolated working directory, so object files and temporary
% linker output never land in the user's working directory or the NF sources.
for i=1:numel(inputs), copyfile(inputs{i},stage); end
if ~strcmp(nf_native_digest(nf_native_inputs(fullfile(stage,filename)),'NF source v1'),sourceHash)
    error('NeuroFreq:NativeChanged','Source changed while staging. Run nf_install again.');
end
if ~isempty(manifest), check_release(stage,fullfile(folder,filename),manifest); end
compile_in(stage,filename,ext);
binary = fullfile(stage,bin);
if ~isfile(binary), error('NeuroFreq:NativeBuild','Compiler did not produce %s.',bin); end
item.binaryHash = nf_native_digest({binary},'NF binary v1');
% Publish only the binary and its checksum. Keep immutable generations so a
% failed or repeated install never overwrites a binary loaded by MATLAB.
publish = fullfile(stage,'out'); mkdir(publish);
movefile(binary,fullfile(publish,bin));
fid = fopen(fullfile(publish,'sha256.txt'),'wt');
if fid<0, error('NeuroFreq:NativeBuild','Could not write build receipt.'); end
fprintf(fid,'%s\n',item.binaryHash); fclose(fid);
[~,uniqueName] = fileparts(stage);
if profileBuild
    % Bind the binary's own digest to its immutable generation name. Editing
    % both a damaged file and its adjacent checksum cannot revive that build.
    final = fullfile(cache,[key '-' item.binaryHash '-' uniqueName]);
else
    final = fullfile(cache,[key '-' uniqueName]);
end
from = javaObject('java.io.File',publish);
to = javaObject('java.io.File',final);
options = javaArray('java.nio.file.CopyOption',1);
options(1) = javaMethod('valueOf','java.nio.file.StandardCopyOption','ATOMIC_MOVE');
javaMethod('move','java.nio.file.Files',from.toPath(),to.toPath(),options);
binary = fullfile(final,bin);
item.binary = stored_location(binary,root,cache);
status = 'built';
end

function check_release(folder,relative,manifest)
% Reject a pending build when its translation unit or shared headers differ from the
% release manifest.
problem=nf_native_release_inputs(folder,relative,manifest);
if ~isempty(problem), error('NeuroFreq:NativeReleaseChanged','%s',problem); end
end

function p = stored_location(p,root,cache)
% Keep the original on-checkout format readable by existing nf_run versions.
% User-profile caches run outside the distribution, including read-only ones.
%
% Represent checkout-owned binary locations relative to the distribution while
% allowing a separately configured cache root.
if strcmp(cache,fullfile(root,'dependencies','_nf_local','native'))
    p=p(numel(root)+2:end);
end
end

function compile_in(stage,filename,ext)
% Compile one staged source with Octave or MATLAB's native toolchain for the local
% extension.
original=pwd; restore=onCleanup(@() cd(original)); %#ok<NASGU>
cd(stage);
if strcmp(filename,'hnf_vendor_gpu_mex.cpp')
    compile_vendor(stage,filename);
elseif exist('OCTAVE_VERSION','builtin')
    [message,status] = mkoctfile('--mex','-O',filename);
    if status~=0, error('NeuroFreq:NativeBuild','mkoctfile failed. %s',message); end
elseif strcmp(ext,'.cu')
    mexcuda('-O','-R2018a',filename);
else
    mex('-O','-R2018a',filename);
end
end

function compile_vendor(stage,filename)
% The adapter math libraries are loaded by the compiled extension at runtime.
% Darwin's single Objective-C++ bridge uses the host SDK; its Metal/MPS symbols
% are resolved at runtime. Compile the object separately because MATLAB and
% Octave drivers differ in how they classify .mm inputs.
% Only sibling source files already verified by nf_native_release_inputs were
% copied into this private build directory. Compile all portable adapters.
portable=dir(fullfile(stage,'nf_*.cpp'));
sources=[{filename},sort({portable.name})];
if ismac
    arch='x86_64'; machine=lower(computer('arch'));
    if contains(machine,'aarch64') || contains(machine,'arm64') || contains(machine,'maca64'), arch='arm64'; end
    object=fullfile(stage,'nf_mps.o');
    [status,msg]=nf_resource_command({'/usr/bin/xcrun','--sdk','macosx','clang++', ...
        '-arch',arch,'-std=c++11','-O2','-fPIC','-fobjc-arc','-fobjc-exceptions', ...
        '-c',fullfile(stage,'nf_mps.mm'),'-o',object},120,131072,32*1024^2);
    if status~=0, error('NeuroFreq:NativeBuild','Apple SDK compilation failed. %s',msg); end
    sources{end+1}=object;
end
if exist('OCTAVE_VERSION','builtin')
    flags={'-std=c++11'};
    if ismac, flags=[flags {'-Wl,-framework,Foundation'}];
    elseif isunix, flags=[flags {'-ldl'}]; end
    [msg,status]=mkoctfile('--mex','-O',sources{:},flags{:},'-o','hnf_vendor_gpu_mex');
    if status~=0, error('NeuroFreq:NativeBuild','Vendor MEX compilation failed. %s',msg); end
else
    flags={};
    if isunix, flags={'CXXFLAGS=$CXXFLAGS -std=c++11'}; end
    if ismac, flags=[flags {'LDFLAGS=$LDFLAGS -framework Foundation'}];
    elseif isunix, flags=[flags {'-ldl'}]; end
    mex('-O','-R2018a',flags{:},sources{:},'-output','hnf_vendor_gpu_mex');
end
end

function remove_stage(folder)
% Delete the private native build stage after success or exception unwinding.
if isfolder(folder), rmdir(folder,'s'); end
end
