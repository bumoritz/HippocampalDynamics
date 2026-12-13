"""Export a session's historical Fig. 3 LFP inputs for MATLAB."""

import argparse
from pathlib import Path

import numpy as np
from scipy.io import savemat


def export_lfp(input_path, output_path):
    """Preserve axis order and zero-based movement indices from the NPZ."""
    with np.load(input_path, allow_pickle=False) as archive:
        times = archive["spectrogram_times"].ravel()
        frequencies = archive["spectrogram_frequencies"].ravel()
        sampling_rate = archive["SR"].item()
        start_offset = archive["TRIAL_START_OFFSET"].item()
        if (sampling_rate != 1000 or start_offset != 2.5 or times.size != 46
                or frequencies.size < 50
                or not np.allclose(times, -2 + 0.2 * np.arange(46), rtol=0, atol=1e-8)
                or not np.array_equal(frequencies[:50], np.arange(50))):
            raise ValueError("Expected a 1 kHz session archive with the historical 46-column spectrogram grid")
        spectrograms = archive["spectrograms"]
        lfp = archive["all_trials_LFP"]
        if (spectrograms.ndim != 3 or spectrograms.shape[1:] != (frequencies.size, times.size)
                or lfp.ndim != 2 or lfp.shape[0] != spectrograms.shape[0] or lfp.shape[1] < 7500):
            raise ValueError("The LFP and spectrogram arrays must share the same trial rows")
        data = {
            "spectrograms": spectrograms[:, :50, :],
            "all_trials_LFP": lfp,
            "spectrogram_times": times,
            "spectrogram_frequencies": frequencies[:50],
            "SR": sampling_rate,
            "TRIAL_START_OFFSET": start_offset,
        }
        for key in ("running_trials_indices", "sitting_trials_indices"):
            indices = archive[key].ravel()
            if not np.issubdtype(indices.dtype, np.integer) or np.any((indices < 0) | (indices >= lfp.shape[0])):
                raise ValueError(f"Invalid zero-based trial rows in {key}")
            data[key] = indices

    with output_path.open("xb") as target:
        try:
            savemat(target, data, oned_as="column", do_compression=True)
        except Exception:
            target.close()
            output_path.unlink()
            raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Per-session comprehensive LFP NPZ")
    parser.add_argument("output", type=Path, help="New MATLAB .mat file")
    args = parser.parse_args()
    if args.output.suffix.lower() != ".mat":
        parser.error("The output must be a .mat file")
    try:
        export_lfp(args.input, args.output)
    except (KeyError, OSError, ValueError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
