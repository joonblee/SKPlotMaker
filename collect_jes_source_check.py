#!/usr/bin/env python3
"""Compare official Total and 22-source-product Run 3 OS b-jet MC yields.

--era Run3 adds all four era spectra before computing the yield differences.
Individual eras or all individual eras can also be selected.
The plot and companion grouped CSV pool ttbar, single top and minor backgrounds.
"""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import uproot

from collect_jetveto_cutflow import ERAS, LUMI

RUN3 = ERAS["Run3"]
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


def group_jes_rows(rows):
    """Sum signed yields by process and mass window before taking differences."""
    groups = defaultdict(lambda: dict.fromkeys(MODES, 0.))
    for row in rows:
        sample = row["sample"]
        if sample == "TTLL_powheg_ext1":
            # The nominal and extension samples each carry the full cross section.
            continue
        signal = re.fullmatch(r"Zp_M-(\d+)_Pt-\d+to\d+_hw7", sample)
        if signal:
            process, mass = "Signal", int(signal[1])
        elif sample in {"TTJJ_powheg", "TTLJ_powheg", "TTLL_powheg"}:
            process, mass = "ttbar", None
        elif sample.startswith("ST_"):
            process, mass = "Single top", None
        else:
            process, mass = "Minor backgrounds", None
        key = row["era"], row["mass_low"], row["mass_high"], process, mass
        for mode in MODES:
            groups[key][mode] += row[mode]

    order = {"ttbar": 0, "Single top": 1, "Minor backgrounds": 2, "Signal": 3}
    return [
        dict(era=era, mass_low=lo, mass_high=hi, process=process, mass_GeV=mass, **yields,
             delta_up=yields["total_up"] - yields["product_up"],
             delta_down=yields["total_down"] - yields["product_down"])
        for (era, lo, hi, process, mass), yields in sorted(
            groups.items(), key=lambda item: (*item[0][:3], order[item[0][3]], item[0][4] or 0)
        )
    ]


def plot_jes(path, rows):
    from jme_plot_style import cms_root, draw_header, draw_y_title

    ROOT = cms_root()
    path.parent.mkdir(parents=True, exist_ok=True)
    canvas = ROOT.TCanvas("jes_source_check", "", 1050, 800)
    canvas.Print(str(path) + "[")
    for period in dict.fromkeys(row["era"] for row in rows):
        background, signal = {}, {}
        for row in rows:
            if row["era"] != period or (row["mass_low"], row["mass_high"]) != (11, 80):
                continue
            values = np.array([row["nominal"], row["delta_up"], row["delta_down"]])
            if row["process"] == "Signal":
                signal[row["mass_GeV"]] = values
            else:
                label = "t#bar{t}" if row["process"] == "ttbar" else row["process"]
                background[label] = values
        for title, yields in (("Background simulation", background),
                              ("Signal simulation", dict(sorted(signal.items())))):
            bins = [(str(name), 100 * values[1:] / values[0])
                    for name, values in yields.items() if values[0] > 0]
            if not bins:
                continue
            canvas.Clear()
            canvas.SetTopMargin(.17)
            canvas.SetLeftMargin(.15)
            canvas.SetBottomMargin(.17)
            low = min(0., min(deltas.min() for _, deltas in bins))
            high = max(0., max(deltas.max() for _, deltas in bins))
            margin = max(.01, .15 * (high - low))
            frame = ROOT.TH1D("jes_frame", "",
                              len(bins), 0., float(len(bins)))
            frame.SetDirectory(0)
            for index, (label, _) in enumerate(bins, 1):
                frame.GetXaxis().SetBinLabel(index, label)
            if title.startswith("Signal"):
                frame.GetXaxis().SetTitle("m_{Z'} [GeV]")
                frame.GetXaxis().CenterTitle()
            frame.SetMinimum(low - margin)
            frame.SetMaximum(high + margin)
            frame.Draw("AXIS")
            zero = ROOT.TLine(0., 0., float(len(bins)), 0.)
            zero.SetLineStyle(2)
            zero.Draw()
            legend = ROOT.TLegend(.67, .72, .94, .82)
            legend.SetBorderSize(0)
            legend.SetFillStyle(0)
            legend.SetTextFont(42)
            legend.SetTextSize(.034)
            graphs = []
            for direction, (colour, marker, offset, label) in enumerate((
                (ROOT.kBlue + 1, 20, .40, "JES up"),
                (ROOT.kRed + 1, 24, .60, "JES down"),
            )):
                graph = ROOT.TGraph(len(bins))
                graph.SetMarkerStyle(marker)
                graph.SetMarkerColor(colour)
                for index, (_, deltas) in enumerate(bins):
                    graph.SetPoint(index, index + offset, deltas[direction])
                graph.Draw("P SAME")
                legend.AddEntry(graph, label, "p")
                graphs.append(graph)
            legend.Draw()
            y_title = draw_y_title(ROOT, canvas, "Yield difference / nominal [%]")
            header = draw_header(ROOT, canvas, period, f"{title}: official Total minus source product",
                                 1000 * LUMI.get(period, 0.))
            canvas.RedrawAxis()
            canvas.Print(str(path))
    canvas.Print(str(path) + "]")
    canvas.Close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True, help="NIsoMuon output directory")
    parser.add_argument("--sample-lists", type=Path, required=True, help="SKNanoAnalyzer/SampleLists")
    parser.add_argument("--out", type=Path, default=Path("jes_source_check.csv"))
    parser.add_argument("--era", choices=("all", "Run3", *RUN3), default="all",
                        help="Run3 combines four eras; this JES prescription check has Run 3 inputs only")
    parser.add_argument("--pdf", type=Path, help="Plot path (default: CSV path with .pdf extension)")
    args = parser.parse_args()
    samples = []
    for name in ("Run3Syst.txt", "Run3signal.txt"):
        for line in (args.sample_lists / name).read_text().splitlines():
            sample = line.partition("#")[0].strip()
            if sample:
                samples.append(sample)
    if not samples or len(samples) != len(set(samples)):
        raise ValueError("Empty or duplicate sample list")
    groups = {"Run3": RUN3} if args.era == "Run3" else {
        era: (era,) for era in (RUN3 if args.era == "all" else (args.era,))
    }
    rows = []
    for period, eras in groups.items():
        for sample in samples:
            spectra = {name: np.zeros(7500) for name in MODES}
            read_any = False
            for era in eras:
                # This extension was produced only for the two 2022 eras.
                if sample == "TTLL_powheg_ext1" and era in ("2023", "2023BPix"):
                    continue
                path = args.base / "JESTotalCheck" / era / f"Skim_NIsoMuon_{sample}.root"
                with uproot.open(path) as handle:
                    if handle["JESTotalCheck/Jobs"].values()[0] < 1:
                        raise ValueError(f"Missing JESTotalCheck jobs in {path}")
                    for name, suffix in MODES.items():
                        spectra[name] += spectrum(handle, suffix)
                read_any = True
            if not read_any:
                continue
            for lo, hi in ((11, 80), (11, 20), (20, 50), (50, 80)):
                yields = {name: values[50*lo:50*hi].sum() for name, values in spectra.items()}
                rows.append(dict(era=period, sample=sample, mass_low=lo, mass_high=hi, **yields,
                    delta_up=yields["total_up"]-yields["product_up"],
                    delta_down=yields["total_down"]-yields["product_down"]))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(args.out)
    grouped = group_jes_rows(rows)
    grouped_path = args.out.with_name(f"{args.out.stem}_grouped.csv")
    with grouped_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=grouped[0])
        writer.writeheader()
        writer.writerows(grouped)
    print(grouped_path)
    pdf = args.pdf or args.out.with_suffix(".pdf")
    plot_jes(pdf, grouped)
    print(pdf)


if __name__ == "__main__":
    main()
