function same = nf_compute_environment_matches(old,current,cal)
% Check runtime/BLAS identity and CPU thread allocation before using a timing.
same = false;
if ~all(isfield(old,{'host','cpu'})) || ~strcmp(nf_resource_value(cal,'runtime',''),version) || ...
        ~strcmp(nf_resource_value(cal,'architecture',''),computer), return; end
hostName = nf_resource_value(current.host,'name',''); cpuModel = nf_resource_value(current.cpu,'model','');
if isempty(hostName) || ~strcmp(hostName,nf_resource_value(old.host,'name','')) || ...
        isempty(cpuModel) || ~strcmp(cpuModel,nf_resource_value(old.cpu,'model','')), return; end
if ~isequal(nf_resource_value(old.host,'arch',''),nf_resource_value(current.host,'arch','')) || ...
        ~isequal(nf_resource_value(old.host,'os',''),nf_resource_value(current.host,'os','')), return; end
if isfield(cal,'blas')
    try, library = version('-blas'); catch, library = ''; end
    if ~strcmp(cal.blas,library), return; end
end
keys = {'availableThreads','affinityList','quotaCPUs'};
for i=1:numel(keys)
    if ~isequaln(nf_resource_value(old.cpu,keys{i},[]),nf_resource_value(current.cpu,keys{i},[])), return; end
end
env = {getenv('OMP_NUM_THREADS'),getenv('OPENBLAS_NUM_THREADS'),getenv('MKL_NUM_THREADS')};
same = isequal(nf_resource_value(cal,'threadEnvironment',{}),env);
end
