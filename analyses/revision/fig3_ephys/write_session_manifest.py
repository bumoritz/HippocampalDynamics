"""Write the manifest and trial maps for the seven archived Fig. 3 sessions."""

import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat

# Session order in SniffinHippo/load_ephys.m after excluding unused entries.
SESSIONS = (
    ("MREV12_20240618", 500),
    ("MREV12_20240624", 499),
    ("MREV12_20240627", 500),
    ("MREV13_20240727", 500),
    ("MREV13_20240729", 500),
    ("COL15_20241030", 500),
    ("COL15_20241031", 500),
)


def write_manifest(lfp_dir, bcon_dir, decoder_dir, output_dir):
    records = []
    for session, count in SESSIONS:
        lfp = (lfp_dir / f"{session}_lfp.mat").resolve()
        bcon = (bcon_dir / f"{session}_bcon.mat").resolve()
        decoder = (decoder_dir / f"{session}_dec_all.mat").resolve()
        lfp_fields = loadmat(lfp, variable_names=["running_trials_indices", "sitting_trials_indices"])
        groups = np.concatenate([lfp_fields[f"{label}_trials_indices"].ravel()
                                 for label in ("running", "sitting")])
        if not np.array_equal(np.sort(groups), np.arange(count)):
            raise ValueError(f"{session}: expected {count} LFP rows across the two groups")
        with h5py.File(bcon) as data:
            if data["bcon/binwise_AW/velocity"].shape != (26, 500):
                raise ValueError(f"{session}: expected 500 BCON trials by 26 bins")
        with h5py.File(decoder) as data:
            dec = data["dec_all"]
            ids = dec["cv/trialsForTrainingSet/combined"][()].ravel()
            if not np.array_equal(ids, np.arange(1, 501)):
                raise ValueError(f"{session}: decoder trial IDs differ from the verified archive")
            for name in ("trainingSet", "trainingSet_seq"):
                if dec[f"analysis/{name}/typeDecodingCorrect"].shape != (25, 500):
                    raise ValueError(f"{session}: unexpected {name} accuracy shape")
        trial_map = (output_dir / f"{session}_trial_map.csv").resolve()
        records.append((session, lfp, bcon, decoder, trial_map))

    output_dir.mkdir(parents=True, exist_ok=True)
    for (_, count), record in zip(SESSIONS, records):
        with record[-1].open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["lfp_row", "behavior_trial_id"])
            writer.writerows((row, row) for row in range(1, count + 1))
    manifest = output_dir / "fig3_sessions.csv"
    with manifest.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["session", "lfp_mat", "bcon_mat", "dec_all_mat", "trial_map"])
        writer.writerows(records)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("lfp_dir", "bcon_dir", "decoder_dir", "output_dir"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    try:
        print(write_manifest(args.lfp_dir, args.bcon_dir, args.decoder_dir, args.output_dir))
    except (KeyError, OSError, ValueError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
