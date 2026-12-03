% NeuroFreq local compute settings, evaluated at each nf_run initialization.
% Master switch. Set false to run NF on the CPU for reference or debugging.
% True allows kernels whose precision, device, memory and timing qualify.
policy.useAccelerators = true;
% GPU GEMM can change floating-point rounding versus the interpreter's BLAS.
% Leave false for exact CPU-reference matrix products in either arithmetic mode.
policy.allowNonBitwiseGemm = false;
% Optional: an observed execution-provider ID (see c.liveInventory.gpus.id).
% A preference allows a slower measured provider, including at unmeasured
% sizes. Device identity, successful calibration and memory still required.
policy.preferredDevice = '';
%
% NF created this copy for this user, machine, interpreter and runtime version.
% Edit this file here. Upgrading the toolbox does not replace your copy.
% The variable "policy" already contains portable defaults. Lines below set
% personal preferences. MATLAB and GNU Octave both understand this script.
%
% Reserve some of the CURRENTLY available memory for other work. For example,
% 0.80 allows a candidate to use at most 80 percent of its reported headroom.
% The job must include inputs, outputs, scratch space and temporary buffers.
% Unknown device headroom cannot establish that an allocation is safe.
policy.memoryFraction = 0.80;
%
% Exclude a device only when you have a reason, such as a busy display GPU.
% Use the exact id reported in config.inventory.gpus; 'cpu' is the host CPU.
% Empty means use evidence from every measured and currently eligible backend.
policy.disabledDevices = {};
%
% An empty setting discovers the independent OpenCL/Metal compute worker.
% To use a site build, set NF_RESOURCE_GPU_WORKER before first initialization,
% or set this to an absolute executable path. Installing a different worker
% does not cause an automatic benchmark during an existing profile's startup.
policy.worker = getenv('NF_RESOURCE_GPU_WORKER');
%
% Machine data and timings are generated in the adjacent resource-profile.mat.
% At the prompt use c = nf_resources('current'); c.liveInventory; c.rankings;
% c.inventory records the machine and allocation observed during calibration.
% c.calibration.dispatch stores external permutation/GEMM correctness and time
% including disk transfers, launch, and discovery. Each row matches a precision,
% real/complex layout, shape family and tested size. Older profiles remain on
% the CPU for these kernels until you create a new profile explicitly.
% c.slurmFile and c.gresFile point to the node and GPU declaration fragments
% from that original inventory. Inside a limited allocation they contain
% diagnostic comments. NF preserves administrator edits on later starts.
% c.slurmDetails.ready describes the original scan, before any file edits.
% Use nf_resource_inventory(c.policy) for a NEW live snapshot without timing.
% NF does not write to /etc/slurm or submit any jobs from this script.
