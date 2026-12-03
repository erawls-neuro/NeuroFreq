% NeuroFreq local compute settings, evaluated at each nf_run initialization.
% Master switch. Set false to run NF on the CPU for reference or debugging.
% True allows kernels whose precision, device, memory and timing qualify.
policy.useAccelerators = true;
% Vendor GPU GEMM can change floating-point rounding versus the interpreter's BLAS.
% Leave false for exact CPU-reference matrix products in either arithmetic mode.
policy.allowNonBitwiseGemm = false;
% Independent opt-in for qualified Fourier and analytic-signal transforms,
% linear convolutions, triangular solves, Cholesky factors and singular values.
% Each operation has separate timings. Byte-exact layout moves need no opt-in.
policy.allowNonBitwiseOperations = false;
% Optional: an observed provider or physical device ID.
% The preference narrows selection to qualified faster providers at a comparable
% measured shape. Use the vendor-qualified ID in config.liveInventory.providers.
policy.preferredDevice = '';
% Add exact real matrix product shapes for your workload. Each row [M N K]
% asks NF to test (M-by-K)*(K-by-N) in single and supported double precision.
% For example, [64 8192 64; 2048 2048 2048] adds a wide and a square job.
% Repeated CPU and vendor timings can take substantial cluster time. NF skips
% shapes that exceed currently known memory headroom. Apply edits by running
% nf_resources('recalibrate') within the intended scheduler allocation.
policy.extraGemmShapes = zeros(0,3);
% FFT rows specify [FFT length, batch count, input stride, input length].
% The stride is the product of input dimensions before the transform axis.
% For fft(X,[],2) on 64 channels x 512 samples x 80 trials add [512 5120 64 512].
policy.extraFftShapes = zeros(0,4);
% FFT2 rows specify [output rows, output columns, pages, input rows, input columns].
policy.extraFft2Shapes = zeros(0,5);
% Convolution rows specify [signal length, kernel length]. Both row/column
% vectors with matching orientation share packing and timing for each mode.
policy.extraConvShapes = zeros(0,2);
policy.extraSvdShapes = zeros(0,2);    % [rows,columns] for singular values only
policy.extraCholSizes = zeros(0,1);    % one SPD matrix order per row
policy.extraTrsmShapes = zeros(0,2);   % [triangular order, right hand sides]
% Example additional permutation case: {[64 512 80],[2 1 3]}.
policy.extraPermuteCases = cell(0,2);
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
% c.inventory lists distinct physical GPUs; c.inventory.providers lists
% runnable vendor libraries. Timings in c.calibration.dispatch include the
% transfer, computation and fully synchronized result readback for each operation.
% Existing CLI timings are ineligible. Explicitly rebuild measurements with
% c = nf_resources('recalibrate'); NF preserves this file and the scheduler
% fragments. Normal startup retains your measurements unchanged.
% c.slurmFile and c.gresFile point to the node and GPU declaration fragments
% from that original inventory. Inside a limited allocation they contain
% diagnostic comments. NF preserves administrator edits on later starts.
% c.slurmDetails.ready describes the original scan, before any file edits.
% Use nf_resource_inventory(c.policy) for a NEW live snapshot without timing.
% NF does not write to /etc/slurm or submit any jobs from this script.
