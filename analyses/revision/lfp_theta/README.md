# Simultaneous electrophysiology and calcium imaging

These tools prepare trial-aligned LFP and theta measurements for the revised manuscript's electrophysiology analysis (Fig. 3). The outputs are intermediate arrays for session and trial alignment to imaging decoder results.

## Requirements and inputs

Use Python 3.9+ and install the dependencies with `python -m pip install -r requirements.txt` from this directory. Export the selected Open Ephys LFP and sync channels as one-dimensional NumPy arrays on the same sample clock. Supply the corresponding MATLAB v7.3 PAQ and BCON files. The PAQ field `paq_beh/sync` maps each behavior trial to a sync pulse. The BCON field `bcon/trialwise_AW/velocity` supplies one speed in cm/s per trial in the same order.

Choose the LFP channel, sync channel, recording, and PAQ index base from the session metadata. Confirm that the detected pulse train aligns throughout the recording before combining LFP with imaging data. Work from the expected session list for the target analysis. The manuscript describes seven sessions from three mice.

```bash
python prepare_lfp_trials.py \
  --lfp lfp.npy --sync sync.npy \
  --paq session_paq_beh.mat --bcon session_bcon.mat \
  --paq-index-base 0 --output trials.npz
python theta_spectrogram.py trials.npz theta.npz
```

The extraction defaults to 30 kHz and a buffer from −2.5 to +7.5 s relative to odor onset, as in the local batch implementation. Sampling rate and buffer sizes are configurable. The default running criterion is speed >10 cm/s. Zero-based `trial_ids` identify the original PAQ/BCON rows kept after dropping incomplete windows and rows with missing sync or velocity. The running and non-running index arrays refer to rows in the extracted arrays. Use the original trial IDs when joining to velocity traces and decoder outputs. If using legacy trial NPZs as input, establish their original trial IDs from the session records before joining.

## Spectrogram and theta outputs

The spectrogram uses 1 s Hann windows, 0.2 s steps, a 150 Hz low-pass filter, and 1 kHz LFP after downsampling. Trial theta measurements use the 25 window centers from 0.2 to 5.0 s and the frequency coordinates from 4 through 8 Hz. The output stores the spectrogram in dB, summed linear theta-bin power, and power-weighted frequency.

The session trim uses the 1st and 99th percentiles of mean delay theta power. The retained trial means supply the minimum and maximum for session scaling. `retained_trial_mask` records the trim. Use this mask for both power and frequency. Normalized values are fractions and individual time bins can fall outside [0, 1]. Any separately adjudicated artifact exclusions belong in the input trial set and its trial-ID map.

Use `--balance-30-hz` only when replaying the corresponding preprocessing setting. The default leaves this additional correction off. The scripts require an explicit data path and surface invalid input and degenerate sessions. For panel-level reproduction, the verified cohort, trial alignment, preprocessing settings, decoder variant and statistical comparisons need to be supplied alongside these intermediates.

## Verify with a behavioral analysis file

`verify_lfp_bcon.py` reads a per-session basic or comprehensive LFP NPZ and matching MATLAB v7.3 BCON file. It checks their recorded velocity values and movement labels against each other, and reports descriptive session-level theta, velocity trajectories and correlations. Explicit zero-based trial IDs are used when supplied by the LFP file. With a legacy archive, the audit requires equal row counts and agreement between the speed arrays in row order. If the session omits trials or contains appended padding, pass the verified mapping with `--trial-map session_trial_map.csv`, using one-based columns `lfp_row,behavior_trial_id`. Include only original rows. For exact figure replay, confirm trial identity with the session's sync records.

```bash
python verify_lfp_bcon.py session_comprehensive.npz session_bcon.mat
python verify_lfp_bcon.py session_comprehensive.npz session_bcon.mat --legacy
python verify_lfp_bcon.py session_fixed_trials_basic.npz session_bcon.mat --legacy --balance-30-hz
```

The second and third commands reproduce the main selection settings of the historical MATLAB plot, including the archived theta row and delay-column indices. Its trial correlations are descriptive full-group calculations. The original plot's balanced trial subset requires the original selected trial IDs or replay settings. The Python audit can run independently of imaging decoder outputs. The MATLAB entry point in `fig3_ephys` takes those outputs for the joint figure replay.
