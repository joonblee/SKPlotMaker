#!/usr/bin/env python3
"""Plot the nominal dimuon-jet fractions produced by --jet-fraction-study."""

import argparse
import os
from pathlib import Path

from jet_veto_review import CR, JET_ID_INPUTS, RUN2, RUN3, plot_jet_id, samples


CHECKOUT_PARENT = Path(__file__).resolve().parent.parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_base = Path("/data6/Users") / os.environ.get("USER", "") / "SKOutput/Run2UL_v3_Run3_v13/NIsoMuon"
    parser.add_argument("--base", type=Path, default=default_base, help="NIsoMuon output directory")
    parser.add_argument("--flat-base", type=Path, help="Override --base for Run 2")
    parser.add_argument("--nano-base", type=Path, help="Override --base for Run 3")
    parser.add_argument(
        "--flat-samples", type=Path,
        default=CHECKOUT_PARENT / "SKFlatAnalyzer/SampleLists/Run2mc.txt",
    )
    parser.add_argument(
        "--nano-samples", type=Path,
        default=CHECKOUT_PARENT / "SKNanoAnalyzer_v13/SampleLists/Run3mc.txt",
    )
    parser.add_argument("--era", choices=("all", "Run2", "Run3", *RUN2, *RUN3), default="all")
    parser.add_argument("--out", type=Path, default=Path("jet_fraction_study"))
    args = parser.parse_args()

    import numpy as np
    import uproot

    eras = {"all": RUN2 + RUN3, "Run2": RUN2, "Run3": RUN3}.get(args.era, (args.era,))
    keys = [
        (region, "on", name)
        for region in CR
        for name in JET_ID_INPUTS
    ]
    edges = np.linspace(0., 1.01, 51)

    args.out.mkdir(parents=True, exist_ok=True)
    for era in eras:
        sample_list = args.flat_samples if era in RUN2 else args.nano_samples
        if not sample_list.is_file():
            parser.error(f"Missing sample list for {era}: {sample_list}")
        base = (args.flat_base if era in RUN2 else args.nano_base) or args.base
        totals = {}
        for kind, aliases in samples(era, sample_list).items():
            totals[kind] = {key: np.zeros((2, 50)) for key in keys}
            for alias in aliases:
                path = base / "JetFractionStudy" / era / f"Skim_NIsoMuon_{alias}.root"
                if not path.is_file():
                    parser.error(f"Missing merged {kind} file: {path}")
                with uproot.open(path) as root:
                    for region, state, name in keys:
                        hist_key = f"JetFractionStudy/{region}/{name}"
                        if hist_key not in root:
                            continue  # This sample had no selected candidates in the region.
                        hist = root[hist_key]
                        if not np.allclose(hist.axis().edges(), edges):
                            raise ValueError(f"Unexpected binning in {path}:{hist_key}")
                        totals[kind][region, state, name] += (hist.values(), hist.variances())
        output = args.out / f"jet_id_{era}.pdf"
        plot_jet_id(output, era, totals)
        print(output)


if __name__ == "__main__":
    main()
