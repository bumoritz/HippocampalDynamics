"""Extract LFP trial windows using the PAQ-to-Open Ephys sync mapping."""

import argparse
from pathlib import Path

import h5py
import numpy as np


def detect_pulses(sync, required_count):
    """Try the original adaptive threshold candidates on normalized sync."""
    sync = np.asarray(sync, dtype=float)
    if not np.isfinite(sync).all() or np.ptp(sync) == 0:
        raise ValueError("Sync input must be finite and contain pulses")
    sync = (sync - sync.min()) / np.ptp(sync)
    mean, std = sync.mean(), sync.std()
    candidates = sorted({0.3, 0.4, 0.5, 0.6, 0.7, 0.8, mean + std,
                         mean + 2 * std, mean + 0.5 * std, (1 + mean) / 2})
    best = np.array([], dtype=int)
    selected = None
    for threshold in candidates:
        high = sync > threshold
        rising = np.flatnonzero(high & ~np.r_[False, high[:-1]])
        if rising.size > best.size:
            best, selected = rising, threshold
        if rising.size >= required_count and rising.size >= 240:
            break
    if best.size < required_count:
        raise ValueError(f"Found {best.size} sync pulses, but PAQ requires {required_count}")
    return best, selected


def extract_trials(lfp, pulses, sync_indices, speed, fs, pre, post, speed_threshold):
    """Keep the original trial row when filtering invalid or incomplete trials."""
    if len(sync_indices) != len(speed):
        raise ValueError("Sync indices and speed must share the same trial rows")
    trials, trial_ids, onsets = [], [], []
    before = round(pre * fs)
    after = round(post * fs)
    for trial_id, (sync_index, velocity) in enumerate(zip(sync_indices, speed)):
        if not np.isfinite(sync_index) or not np.isfinite(velocity):
            continue
        if not float(sync_index).is_integer() or not 0 <= sync_index < len(pulses):
            raise ValueError(f"Invalid sync index on trial row {trial_id}: {sync_index}")
        onset = int(pulses[int(sync_index)])
        start, stop = onset - before, onset + after
        if start < 0 or stop > len(lfp):
            continue
        trial = lfp[start:stop]
        if np.isfinite(trial).all():
            trials.append(trial)
            trial_ids.append(trial_id)
            onsets.append(onset)
    if not trials:
        raise ValueError("No finite, complete LFP trials could be extracted")
    trial_ids = np.asarray(trial_ids)
    speed = speed[trial_ids]
    return {
        "all_trials_LFP": np.stack(trials),
        "trial_ids": trial_ids,
        "trigger_times": np.asarray(onsets) / fs,
        "trial_wise_speed": speed,
        "running_trials_indices": np.flatnonzero(speed > speed_threshold),
        "sitting_trials_indices": np.flatnonzero(speed <= speed_threshold),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lfp", required=True, type=Path, help="LFP channel as a 1-D .npy array")
    parser.add_argument("--sync", required=True, type=Path, help="Sync channel as a 1-D .npy array")
    parser.add_argument("--paq", required=True, type=Path, help="MAT v7.3 file with paq_beh/sync")
    parser.add_argument("--bcon", required=True, type=Path, help="MAT v7.3 file with bcon/trialwise_AW/velocity")
    parser.add_argument("--paq-index-base", required=True, type=int, choices=(0, 1))
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--fs", type=int, default=30_000)
    parser.add_argument("--pre", type=float, default=2.5, help="Seconds before odor onset")
    parser.add_argument("--post", type=float, default=7.5, help="Seconds after odor onset")
    parser.add_argument("--speed-threshold", type=float, default=10.0, help="Running threshold in cm/s")
    args = parser.parse_args()
    if args.fs <= 0 or args.pre < 0 or args.post <= 0 or args.output.suffix != ".npz":
        parser.error("Provide positive sampling rate and duration and an .npz output path")
    if args.output.exists():
        parser.error(f"Output already exists: {args.output}")

    lfp = np.load(args.lfp, mmap_mode="r", allow_pickle=False)
    sync = np.load(args.sync, mmap_mode="r", allow_pickle=False)
    if lfp.ndim != 1 or sync.shape != lfp.shape or not lfp.size:
        parser.error("LFP and sync must be nonempty vectors on the same sample clock")
    with h5py.File(args.paq, "r") as paq:
        sync_indices = np.asarray(paq["paq_beh/sync"], dtype=float).ravel() - args.paq_index_base
    with h5py.File(args.bcon, "r") as bcon:
        speed = np.asarray(bcon["bcon/trialwise_AW/velocity"], dtype=float).ravel()
    valid_sync = sync_indices[np.isfinite(sync_indices)]
    if (len(sync_indices) != len(speed) or not len(valid_sync) or np.min(valid_sync) < 0
            or np.any(valid_sync != np.floor(valid_sync))):
        parser.error("PAQ sync and BCON velocity must use the same trial order and matching indices")

    pulses, threshold = detect_pulses(sync, int(np.max(valid_sync)) + 1)
    trials = extract_trials(lfp, pulses, sync_indices, speed, args.fs, args.pre, args.post,
                            args.speed_threshold)
    np.savez_compressed(args.output, **trials, SR=args.fs, TRIAL_START_OFFSET=args.pre,
                        TRIAL_END_OFFSET=args.post, SPEED_THRESH=args.speed_threshold,
                        sync_threshold=threshold, sync_pulse_count=len(pulses))


if __name__ == "__main__":
    main()
