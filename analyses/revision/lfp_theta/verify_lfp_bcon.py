"""Check an LFP archive against its BCON file and summarize the LFP-only measures."""

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.stats import pearsonr

from theta_spectrogram import compute_spectrograms, measure_theta


def read_behavior(path):
    """MATLAB v7.3 stores the trial-by-bin matrix in bin-by-trial order."""
    with h5py.File(path, "r") as mat:
        speed = np.asarray(mat["bcon/trialwise_AW/velocity"], dtype=float).ravel()
        velocity = np.asarray(mat["bcon/binwise_AW/velocity"], dtype=float).T
    if velocity.shape != (speed.size, 26):
        raise ValueError("Expected BCON velocity with 26 bins and one mean per trial")
    if not np.allclose(np.nanmean(velocity, axis=1), speed, rtol=1e-8, atol=1e-8, equal_nan=True):
        raise ValueError("BCON trial-wise speed disagrees with the mean of its 26 velocity bins")
    return speed, velocity


def align_velocity(archive, bcon_speed, bcon_velocity, trial_map):
    """Check an explicit trial map, or check all rows in archive order."""
    speed = archive["trial_wise_speed"].ravel()
    n_trials = speed.size
    n_padded = int(archive["n_padded_trials"].item()) if "n_padded_trials" in archive else 0
    lfp_rows = np.arange(n_trials)
    ids = archive["trial_ids"].ravel() if "trial_ids" in archive else lfp_rows
    if trial_map is not None:
        with trial_map.open(newline="") as handle:
            mapping = csv.DictReader(handle)
            columns = ("lfp_row", "behavior_trial_id")
            if not set(columns).issubset(mapping.fieldnames or []):
                raise ValueError("Trial-map CSV needs one-based lfp_row and behavior_trial_id columns")
            pairs = [(int(row[columns[0]]) - 1, int(row[columns[1]]) - 1) for row in mapping]
        if not pairs:
            raise ValueError("The trial map contains no mapped rows")
        lfp_rows, ids = np.asarray(sorted(pairs)).T
    elif "trial_ids" not in archive and bcon_speed.size != n_trials:
        raise ValueError(f"LFP/BCON trial counts disagree ({n_trials} LFP, {bcon_speed.size} BCON)")

    if (ids.size != lfp_rows.size or ids.dtype.kind not in "iu" or np.unique(ids).size != ids.size
            or np.unique(lfp_rows).size != lfp_rows.size or np.any((ids < 0) | (ids >= bcon_speed.size))
            or np.any((lfp_rows < 0) | (lfp_rows >= n_trials))):
        raise ValueError("LFP and behavior rows must be unique, valid trial IDs")
    # The historical padding routine appends repeats of the starting trials.
    if np.any(lfp_rows >= n_trials - n_padded):
        raise ValueError("The LFP export contains padded rows. Supply a trial map that omits them")
    matches = np.isclose(speed[lfp_rows], bcon_speed[ids], rtol=1e-7, atol=1e-7)
    if not np.all(matches):
        raise ValueError(f"LFP/BCON speeds disagree in {np.count_nonzero(~matches)}/{ids.size} rows")
    return lfp_rows, speed, bcon_velocity[ids]


def read_groups(archive, speed):
    """Verify the archived movement labels against the running threshold."""
    groups = {}
    for label, key in (("running", "running_trials_indices"), ("non_running", "sitting_trials_indices")):
        rows = archive[key].ravel()
        if (rows.dtype.kind not in "iu" or np.unique(rows).size != rows.size
                or np.any((rows < 0) | (rows >= speed.size))):
            raise ValueError(f"Invalid trial indices in {key}")
        mask = np.zeros(speed.size, dtype=bool)
        mask[rows] = True
        groups[label] = mask
    if not np.array_equal(groups["running"], speed > 10) or not np.array_equal(groups["non_running"], speed <= 10):
        raise ValueError("Archived movement labels differ from the 10 cm/s threshold")
    return groups


def legacy_theta(spectra, frequencies, times):
    """Use the active SniffinHippo/load_ephys.m settings by array position."""
    if (not np.array_equal(frequencies[3:8], np.arange(3, 8))
            or not np.allclose(times[10:35], np.arange(25) * 0.2, rtol=0, atol=1e-8)):
        raise ValueError("Historical replay requires the original frequency and delay-column coordinates")
    linear = 10 ** (spectra[:, 3:8, 10:35] / 10)
    power = linear.sum(axis=1)
    frequency = (linear * np.arange(4, 9)[None, :, None]).sum(axis=1) / power
    trial_mean = power.mean(axis=1)
    low, high = np.quantile(trial_mean, [0.01, 0.99], method="hazen")
    keep = (trial_mean > low) & (trial_mean < high)
    if keep.sum() < 2 or np.ptp(trial_mean[keep]) == 0:
        raise ValueError("No usable theta range after the historical trim")
    return (power - trial_mean[keep].min()) / np.ptp(trial_mean[keep]), frequency, keep, times[10:35]


def describe(theta, freq, keep, times, velocity, masks):
    report = {"theta_times_s": times.tolist(), "n_retained": int(keep.sum())}
    for name, group in {**masks, "combined": np.ones(keep.size, dtype=bool)}.items():
        rows = keep & group
        if not np.any(rows):
            raise ValueError(f"The {name} group is empty after trimming")
        powers = theta[rows].mean(axis=1)
        speeds = velocity[rows].mean(axis=1)
        coefficient = None
        if rows.sum() >= 3 and np.ptp(powers) > 0 and np.ptp(speeds) > 0:
            coefficient = float(pearsonr(powers, speeds).statistic)
        report[name] = {
            "n": int(rows.sum()),
            "theta_power_percent": float(100 * theta[rows].mean()),
            "theta_frequency_hz": float(freq[rows].mean()),
            "theta_speed_r": coefficient,
            "theta_power_by_bin_percent": (100 * theta[rows].mean(axis=0)).tolist(),
            "speed_by_bin_cm_s": velocity[rows, :25].mean(axis=0).tolist(),
        }
    return report


def verify(lfp_path, bcon_path, legacy=False, balance_30_hz=False, trial_map=None):
    bcon_speed, bcon_velocity = read_behavior(bcon_path)
    with np.load(lfp_path, allow_pickle=False) as archive:
        lfp_rows, speed, velocity = align_velocity(archive, bcon_speed, bcon_velocity, trial_map)
        mask_groups = read_groups(archive, speed)
        selection = slice(None) if lfp_rows.size == speed.size else lfp_rows
        masks = {name: mask[selection] for name, mask in mask_groups.items()}
        if "spectrograms" in archive:
            if balance_30_hz:
                raise ValueError("Use --balance-30-hz with a basic archive without saved spectra")
            spectra = archive["spectrograms"][selection]
            frequencies = archive["spectrogram_frequencies"].ravel()
            times = archive["spectrogram_times"].ravel()
        else:
            trials = archive["all_trials_LFP"][selection]
            fs = int(archive["SR"].item())
            offset = float(archive["TRIAL_START_OFFSET"].item())
            _, spectra, frequencies, times = compute_spectrograms(trials, fs, offset, balance_30_hz)
        if spectra.shape != (lfp_rows.size, frequencies.size, times.size):
            raise ValueError("Expected a per-session trial × frequency × time spectrogram")
        if not (np.isfinite(spectra).all() and np.isfinite(velocity).all()):
            raise ValueError("Nonfinite LFP or velocity values require session-specific exclusions")
        if legacy:
            theta, freq, keep, delay_times = legacy_theta(spectra, frequencies, times)
        else:
            _, theta, freq, keep, delay_times = measure_theta(spectra, frequencies, np.round(times, 9))
        if delay_times.size != 25:
            raise ValueError("Expected 25 theta time bins across the delay")
        return {
            "archive_trial_rows": speed.size,
            "matched_trial_rows": lfp_rows.size,
            "theta_selection": "legacy_plot_indices" if legacy else "physical_4_to_8_hz",
            **describe(theta, freq, keep, delay_times, velocity, masks),
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lfp", type=Path, help="Per-session basic or comprehensive LFP NPZ")
    parser.add_argument("bcon", type=Path, help="Corresponding BCON MAT v7.3")
    parser.add_argument("--legacy", action="store_true", help="Replay the original positional theta and delay selection")
    parser.add_argument("--balance-30-hz", action="store_true", help="Apply the optional correction to a basic archive")
    parser.add_argument("--trial-map", type=Path, help="CSV with one-based lfp_row and behavior_trial_id")
    args = parser.parse_args()
    try:
        result = verify(args.lfp, args.bcon, legacy=args.legacy, balance_30_hz=args.balance_30_hz, trial_map=args.trial_map)
    except (KeyError, OSError, ValueError) as exc:
        parser.exit(1, f"{exc}\n")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
