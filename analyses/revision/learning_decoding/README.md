# First-odor decoding across learning

`summarise_block_decoding.m` summarizes the existing Bayesian decoder's trial-wise first-odor accuracies for the revised Fig. 4h–k. It extracts a block profile, first and last block profiles, first-vs-last three-block dissimilarity (1 − Pearson correlation), and each block's slope of accuracy over time. The caller supplies the selected cohort and the decoder outputs.

The archived `FigR1_dec_blocks_aligned_blocks.m` loads two `*_100t_1_combined_min23.mat` files per switch from its block-analysis outputs. Each file contains a `dec_100t` cell array. Use one animal and one switch per call. Pass 13 chronologically ordered 100-trial blocks spanning the two days of the switch. Each block is a trials-by-time-bins matrix with accuracy fractions and NaNs for missing observations. Pass the aligned delay-bin centers in seconds. In the repository's decoder structs, the corresponding field is typically `analysis.trainingSet_seq.typeDecodingCorrect` for sequence cells.

```matlab
firstDay = load(firstDayFile, 'dec_100t');
secondDay = load(secondDayFile, 'dec_100t');
decBlocks = [firstDay.dec_100t(:); secondDay.dec_100t(:)];
accuracy = cellfun(@(dec) dec.analysis.trainingSet_seq.typeDecodingCorrect, ...
    decBlocks, 'UniformOutput', false);
result = summarise_block_decoding(accuracy, 0.2:0.2:5);
```

Slopes are in accuracy fraction per second. Multiply by 20 for the archived plot's percentage points per 0.2 s bin. Dissimilarity is computed over matched nonmissing delay bins and is undefined for a constant early or late profile. The revised cohort was selected for consistent running classification in all 13 blocks across the two days. Parallel analyses with matched cell counts for Extended Data Fig. 3j–m use a separate decoder configuration and cohort.
