Demo: EEGLAB sample dataset
===========================

The repository includes EEGLAB's visual experiment sample and a synthetic
signal with clean and noise-corrupted versions. After ``nf_install``, run
either demo from MATLAB or GNU Octave:

.. code-block:: matlab

  root = fileparts(which('nf_install'));
  addpath(fullfile(root,'demo','timefrequency'));
  demo_EEGLAB
  demo_synthetic

Both demos use standard arithmetic when called directly and inherit the
arithmetic mode of an enclosing NF call. To compare the same transforms
using robust arithmetic, run ``demo_synthetic('arithmetic','robust')``.

The EEGLAB demo removes the EOG channels, prepares the trials and compares
nine transforms. The scalp maps show mean 8–12 Hz power, while the adjacent
panels show the surface at the channel labeled Pz. For transforms with
linear oscillator phase, the second figure shows inter-trial phase
coherence (ITPC). The Rihaczek distribution has a different phase
interpretation. The synthetic demo compares both signals at the full time
scale and in a low-frequency detail view. Its quadratic transforms use the
same five-second excerpt to limit memory use. MATLAB uses Wavelet Toolbox
for CWT. Octave calls NeuroFreq's analytic Morlet implementation. The
synthetic demo uses a signed, integer-lag Wigner–Ville distribution in
Octave, evaluated once per input sample. Its magnitude and display grids
differ from the MATLAB ``wvd`` result. When EEGLAB is absent, Octave reads
the embedded sample data directly and shows measured scalp values as
colored sensors.

For a single linear transform, this function body runs within
``nf_run(@my_analysis)``:

.. code-block:: matlab

  root = fileparts(which('nf_install'));
  EEG = pop_loadset('filename',fullfile(root,'demo','timefrequency','eeglab_sample.set'));
  EEG = pop_select(EEG,'nochannel',{'EOG1','EOG2'});
  EEG = nf_prepdata(EEG);
  TF = nf_tftransform(EEG,'method','dcwt','freqs',1:30,'times',[-0.5 1]);
  avg = nf_normbase(TF,'BaselineMethod','none');
  nf_viewerapp(avg);

.. image:: nf_gui_screenshot.png
  :width: 800
