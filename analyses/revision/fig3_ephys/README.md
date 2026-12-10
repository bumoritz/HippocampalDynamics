# Figure 3 electrophysiology

`load_ephys.m` adapts the final plotting script from the SniffinHippo analysis checkout. The original `Summary_Master.m` called `summary.m` with `ops.do_ephysDataSummary` enabled to load BCON and decoder structs. The entry point here reads those files directly and joins the rows on behavioral trial ID.

| Figure panels | Inputs and calculation |
| --- | --- |
| 3a–d | LFP waveform and spectrograms, running groups and session-level theta measurements |
| 3e–f | Trial-wise theta, mean velocity across the 26 BCON columns, and all-cell accuracy from `dec_all.analysis.trainingSet.typeDecodingCorrect` |
| 3g–i | 25-bin velocity, theta and sequence-cell accuracy trajectories from `bcon.binwise_AW.velocity` and `dec_all.analysis.trainingSet_seq.typeDecodingCorrect`, with paired tests and BH-FDR |
| 3j–k | Pearson correlations over the 25 bins from each of seven sessions per movement group |

## Verified inputs

For each session, use `<session>_bcon.mat` and `<session>_dec_all.mat` with the corresponding LFP archive. Both accuracy arrays are 500 trials by 25 bins and their rows follow `dec_all.cv.trialsForTrainingSet.combined`. LFP mean velocities agree with BCON on all mapped rows.

| Session | Mapped behavioral trial IDs | Retained trials | Running trials retained |
| --- | --- | ---: | ---: |
| MREV12_20240618 | 1–500 | 490 | 435 |
| MREV12_20240624 | 1–499 | 489 | 376 |
| MREV12_20240627 | 1–500 | 490 | 155 |
| MREV13_20240727 | 1–500 | 490 | 479 |
| MREV13_20240729 | 1–500 | 490 | 445 |
| COL15_20241030 | 1–500 | 490 | 368 |
| COL15_20241031 | 1–500 | 490 | 336 |
| **Total** | | **3429** | **2594** |

The working script listed ten sessions. The seven above reproduce the final trial counts and bin-wise correlations. MREV13_20240725 has padded LFP rows and is outside the final set. COL15_20241101 and COL15_20241104 are outside the original plotting loop. No input from these three sessions is required.

## Run

1. Install the Python requirements in [lfp_theta](../lfp_theta/README.md). For each of the six sessions with a `<session>_fixed_trials_basic_2_7.npz` archive, generate the comprehensive LFP archive with the historical 30 Hz correction. For COL15_20241031, start with the saved `COL15_20241031_comprehensive_ANALYSIS_2_7_backup_20251106_164151.npz`.

   ```bash
   session=MREV12_20240618
   python analyses/revision/lfp_theta/theta_spectrogram.py \
       "${session}_fixed_trials_basic_2_7.npz" "${session}_spectra.npz" --balance-30-hz
   ```

   Verify LFP and BCON identity with `verify_lfp_bcon.py --legacy`. Use `--balance-30-hz` when verifying the raw archive or read the saved spectra directly. For MREV12_20240624 use the generated trial map in step 2 with `--trial-map`. The 499 LFP rows align to the first 499 BCON and decoder rows.

2. Export each comprehensive archive as `<session>_lfp.mat`. Then write the seven-session manifest with one-based maps from the verified archive order. The three input directories contain the exported LFP, original BCON and original decoder MAT files, respectively. They may be the same directory.

   ```bash
   mkdir -p lfp
   python analyses/revision/fig3_ephys/export_legacy_lfp.py "${session}_spectra.npz" "lfp/${session}_lfp.mat"
   python analyses/revision/fig3_ephys/write_session_manifest.py lfp bcon dec fig3_inputs
   ```

   For other session files, check trial identity against the session sync records and supply a CSV with columns `session,lfp_mat,bcon_mat,dec_all_mat,trial_map`. Use absolute paths and one-based `lfp_row,behavior_trial_id` maps.

3. Run MATLAB with Statistics and Machine Learning Toolbox and Signal Processing Toolbox from the repository root.

   ```matlab
   addpath('analyses/revision/fig3_ephys');
   addpath(genpath('utils'));
   results = load_ephys('fig3_inputs/fig3_sessions.csv', 'fig3_outputs', 0);
   ```

   The script writes `Fig6_ephys_spectrgrams.pdf` (3a,b), `Fig6_ephys_binwise-correlation.pdf` (3c–k), and `Fig3_replay_statistics.mat`. It records the seed, balanced trial IDs, example trial IDs and statistics. The example traces use the selected trial's original row.

## Replay checks

The historical spectrogram selection uses MATLAB rows 4–8, which contain 3–7 Hz, with frequency weights labeled 4–8 Hz. Delay columns 11–35 span 0–4.8 s. This preserves the plotted values. The [LFP preprocessing](../lfp_theta/README.md) also offers an analysis using physical 4–8 Hz coordinates.

Independent numerical checks with the seven archived sessions gave Fig. 3j pooled `r = 0.473664`, and Fig. 3k pooled and running `r = 0.307686` and `r = 0.543339`. The paired bin-wise sequence-decoding trajectory passes 5% BH-FDR in bins 18–25.

The 3c,d panels use the archived rank-sum tests. The 3e,f panels pair 643 positive-speed non-running trials with an equal random sample of running trials. Replay uses the supplied seed and records the sampled trial IDs. The original random state is unavailable.
