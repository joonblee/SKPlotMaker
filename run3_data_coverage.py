#!/usr/bin/env python3
"""Intersect NPS Run 3 muon-input lumisections with the applied certified masks."""
import argparse
import csv
import json
from pathlib import Path

import uproot

ERAS = ("2022", "2022EE", "2023", "2023BPix")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="SKNano data/Run3_v13_Run2_v9")
    parser.add_argument("--golden-2022", type=Path, required=True)
    parser.add_argument("--golden-2023", type=Path, required=True)
    parser.add_argument("--processed-files", type=Path,
                        help="Optional list of exact processed input file paths, one per line")
    parser.add_argument("--out", type=Path, default=Path("run3_data_coverage.csv"))
    args = parser.parse_args()
    requested = None
    if args.processed_files:
        requested = {line.strip() for line in args.processed_files.read_text().splitlines() if line.strip()}
    used = set()
    rows = []
    for era in ERAS:
        mask = json.loads((args.golden_2022 if era.startswith("2022") else args.golden_2023).read_text())
        sample_dir = args.data / era / "Sample"
        info = json.loads((sample_dir / "CommonSampleInfo.json").read_text())
        certified = set()
        inputs = 0
        for stream in (("Muon",) if era.startswith("2022") else ("Muon0", "Muon1")):
            for period in info[stream]["periods"]:
                manifest = sample_dir / "ForSNU" / f"{stream}_{period}.json"
                paths = json.loads(manifest.read_text())["path"]
                if not paths:
                    raise ValueError(f"Empty input manifest {manifest}")
                for path in paths:
                    if requested is not None and path not in requested:
                        continue
                    if path in used:
                        raise ValueError(f"Duplicate input file {path}")
                    with uproot.open(path) as handle:
                        lumis = handle["LuminosityBlocks"].arrays(["run", "luminosityBlock"], library="np")
                        for r, ls in zip(lumis["run"], lumis["luminosityBlock"]):
                            r, ls = int(r), int(ls)
                            if any(lo <= ls <= hi for lo, hi in mask.get(str(r), ())):
                                certified.add((r, ls))
                    used.add(path)
                    inputs += 1
        if not certified:
            raise ValueError(f"No certified input lumisections in {era}")
        runs = sorted({r for r, _ in certified})
        rows.append(dict(era=era, input_files=inputs, first_run=runs[0], last_run=runs[-1],
                         n_runs=len(runs), n_lumisections=len(certified), runs=" ".join(map(str, runs))))
    if requested is not None and used != requested:
        raise ValueError(f"{len(requested - used)} requested paths are outside the configured manifests")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(args.out)


if __name__ == "__main__":
    main()
