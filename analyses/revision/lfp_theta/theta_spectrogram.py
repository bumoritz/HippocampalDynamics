"""Compute trial-aligned spectrograms and per-trial theta measurements."""

import argparse
from pathlib import Path

import numpy as np
from scipy.signal import butter, filtfilt, spectrogram, welch


def balance_30_hz(trial, fs):
    """Apply the optional 30 Hz correction from the local batch pipeline."""
    segment = min(8192, trial.size // 2)
    frequencies, psd = welch(trial, fs, nperseg=segment, noverlap=segment // 2)
    i20, i25, i30, i35, i40 = [np.argmin(abs(frequencies - hz)) for hz in (20, 25, 30, 35, 40)]
    reference = np.mean(np.r_[psd[i20:i25], psd[i35:i40]])
    peak = psd[i30]
    if peak <= reference:
        return trial

    reduction = 1.2 * reference / peak
    if peak > 1.5 * reference:
        reduction *= 1.2
    order = 2 if peak > 3 * reference else 1
    b, a = butter(order, [29.8, 30.2], btype="bandstop", fs=fs)
    weight = min(0.85, 1 - reduction)
    return (1 - weight) * trial + weight * filtfilt(b, a, trial)


def compute_spectrograms(trials, fs, offset, correct_30_hz=False):
    """Use 1 s Hann windows and 0.2 s steps on a 1 kHz signal."""
    target_fs = 1000
    if fs < target_fs or fs % target_fs:
        raise ValueError("Input sampling rate must be a positive multiple of 1000 Hz")
    if trials.ndim != 2 or not trials.shape[0] or trials.shape[1] < fs or not np.isfinite(trials).all():
        raise ValueError("Provide a finite trials × samples array with at least one second per row")

    b, a = butter(4, 150, btype="low", fs=fs)
    stride = fs // target_fs
    processed, spectra = [], []
    for trial in trials:
        trial = filtfilt(b, a, trial)[::stride]
        if correct_30_hz:
            trial = balance_30_hz(trial, target_fs)
        frequencies, times, psd = spectrogram(trial, fs=target_fs, window="hann",
                                               nperseg=target_fs, noverlap=800)
        times = np.round(times - offset, 9)
        keep = (times >= -2) & (times <= 7)
        power = psd[:, keep] * (frequencies[1] - frequencies[0])
        processed.append(trial)
        spectra.append(10 * np.log10(power + 1e-12))
    return np.stack(processed), np.stack(spectra), frequencies, times[keep]


def measure_theta(spectra_db, frequencies, times):
    """Use frequency coordinates and trim trial means within each session."""
    band = (frequencies >= 4) & (frequencies <= 8)
    delay = (times > 0) & (times <= 5)
    if not np.any(band) or not np.any(delay):
        raise ValueError("Spectrogram needs 4–8 Hz frequency bins and post-odor delay bins")
    linear = 10 ** (spectra_db[:, band, :][:, :, delay] / 10)
    power = linear.sum(axis=1)
    frequency = (linear * frequencies[band, None]).sum(axis=1) / power
    trial_mean = power.mean(axis=1)
    low, high = np.quantile(trial_mean, [0.01, 0.99])
    keep = (trial_mean >= low) & (trial_mean <= high)
    if keep.sum() < 2 or np.ptp(trial_mean[keep]) == 0:
        raise ValueError("At least two retained trials with distinct mean powers are required")
    lower = trial_mean[keep].min()
    span = np.ptp(trial_mean[keep])
    normalized = (power - lower) / span
    normalized[~keep] = np.nan
    return power, normalized, frequency, keep, times[delay]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Trial-aligned NPZ from prepare_lfp_trials.py or the batch preprocessor")
    parser.add_argument("output", type=Path)
    parser.add_argument("--balance-30-hz", action="store_true", help="Apply the optional legacy correction")
    args = parser.parse_args()
    if args.output.suffix != ".npz" or args.output.exists():
        parser.error("Output must be a new .npz file")
    with np.load(args.input, allow_pickle=False) as data:
        trials = data["all_trials_LFP"]
        fs, offset = int(data["SR"].item()), float(data["TRIAL_START_OFFSET"].item())
        metadata = {key: data[key] for key in ("trial_ids", "trigger_times", "trial_wise_speed",
                    "running_trials_indices", "sitting_trials_indices", "n_padded_trials") if key in data}
    lfp, spectrograms, frequencies, times = compute_spectrograms(trials, fs, offset, args.balance_30_hz)
    power, normalized, frequency, keep, delay_times = measure_theta(spectrograms, frequencies, times)
    np.savez_compressed(
        args.output, **metadata, all_trials_LFP=lfp, SR=1000, TRIAL_START_OFFSET=offset,
        spectrograms=spectrograms, spectrogram_frequencies=frequencies, spectrogram_times=times,
        theta_power=power, theta_power_normalized=normalized, theta_frequency=frequency,
        retained_trial_mask=keep, theta_times=delay_times, balance_30_hz=args.balance_30_hz,
    )


if __name__ == "__main__":
    main()
