#!/usr/bin/env python3
"""Compare official Total and 22-source-product Run 3 OS b-jet MC yields."""
import argparse
import csv
from pathlib import Path

import numpy as np
import uproot

MODES = {"nominal": "", "total_up": "_Syst_JetEnUp", "total_down": "_Syst_JetEnDown",
         "product_up": "_Syst_SourceProductUp", "product_down": "_Syst_SourceProductDown"}


def spectrum(handle, suffix):
    region = "OS_POGMedium_tight_BJet" + suffix + "_NIsoDimuon"
    key = f"{region}/Dilepton_Mass___{region}"
    if key not in handle:  # The producer books a spectrum on its first passing event.
        return np.zeros(7500)
    contents, edges = handle[key].to_numpy()
    if contents.shape != (7500,) or not np.allclose(edges, np.linspace(0, 150, 7501)):
        raise ValueError(f"Unexpected mass binning: {handle.file_path}:{key}")
    if not np.isfinite(contents).all():
        raise ValueError(f"Nonfinite bin in {handle.file_path}:{key}")
    return contents


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True, help="NIsoMuon output directory")
    parser.add_argument("--sample-lists", type=Path, required=True, help="SKNanoAnalyzer/SampleLists")
    parser.add_argument("--out", type=Path, default=Path("jes_source_check.csv"))
    args = parser.parse_args()
    samples = []
    for name in ("Run3Syst.txt", "Run3signal.txt"):
        for line in (args.sample_lists / name).read_text().splitlines():
            sample = line.partition("#")[0].strip()
            if sample:
                samples.append(sample)
    if not samples or len(samples) != len(set(samples)):
        raise ValueError("Empty or duplicate sample list")
    rows = []
    for era in ("2022", "2022EE", "2023", "2023BPix"):
        for sample in samples:
            # This extension was produced only for the two 2022 eras.
            if sample == "TTLL_powheg_ext1" and era in ("2023", "2023BPix"):
                continue
            path = args.base / "JESTotalCheck" / era / f"Skim_NIsoMuon_{sample}.root"
            with uproot.open(path) as handle:
                if handle["JESTotalCheck/Jobs"].values()[0] < 1:
                    raise ValueError(f"Missing JESTotalCheck jobs in {path}")
                spectra = {name: spectrum(handle, suffix) for name, suffix in MODES.items()}
            for lo, hi in ((11, 80), (11, 20), (20, 50), (50, 80)):
                yields = {name: values[50*lo:50*hi].sum() for name, values in spectra.items()}
                rows.append(dict(era=era, sample=sample, mass_low=lo, mass_high=hi, **yields,
                    delta_up=yields["total_up"]-yields["product_up"],
                    delta_down=yields["total_down"]-yields["product_down"]))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(args.out)


if __name__ == "__main__":
    main()
