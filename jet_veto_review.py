#!/usr/bin/env python3
"""Summarise the paired NIsoMuon JMEReview outputs and draw jet eta-phi maps.

Read one merged ROOT file per submitted sample or data period. The two sample
lists must come from the analyser checkouts used for production. The same DY
and ttbar alternatives are excluded as in their --jme-review launchers.
"""
import argparse
import csv
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import uproot


RUN2 = ("2016preVFP", "2016postVFP", "2017", "2018")
RUN3 = ("2022", "2022EE", "2023", "2023BPix")
PERIODS = {
    "2016preVFP": ("B_ver2", "C", "D", "E", "F"),
    "2016postVFP": ("F", "G", "H"), "2017": tuple("BCDEF"), "2018": tuple("ABCD"),
    "2022": tuple("CD"), "2022EE": tuple("EFG"),
    "2023": ("C_v1", "C_v2", "C_v3", "C_v4"), "2023BPix": ("D_v1", "D_v2"),
}
CR = ("OS_LightJet", "SS_BJet")
SR = "OS_BJet"


def states(era):
    if era.startswith("2016"):
        return ("off", "on", "all")
    if era in RUN3:
        return ("off", "on", "recommended")
    return ("off", "on")


def samples(era, list_path):
    """Return expected data and MC aliases for the default review launch."""
    streams = ("SingleMuon",) if era in RUN2 else ("Muon",)
    if era.startswith("2023"):
        streams = ("Muon0", "Muon1")
    data = [f"{stream}_{p}" for stream in streams for p in PERIODS[era]]
    mc = []
    for line in list_path.read_text().splitlines():
        fields = line.partition("#")[0].split()
        if not fields:
            continue
        name = fields[0]
        if (name.startswith("DYJets") and name.endswith("_MG")) or name == "TTLL_powheg_ext1":
            continue
        mc.append(name)
    if not mc or len(mc) != len(set(mc)):
        raise ValueError(f"Empty or duplicate background entries in {list_path}")
    return {"Data": data, "MC": mc}


def vector(directory, key, size, optional=False):
    if optional and key not in directory:
        return np.zeros(size)
    obj = directory[key]
    values = obj.values()
    if values.shape != (size,) or not np.array_equal(obj.axis().edges(), np.arange(size + 1) - .5):
        raise ValueError(f"Unexpected axis for {key}")
    if not np.isfinite(values).all():
        raise ValueError(f"Nonfinite bin in {key}")
    return values


def check_counts(left, right, location):
    if not np.allclose(left, right, rtol=1e-8, atol=1e-6):
        raise ValueError(f"Inconsistent counts in {location}: {left} vs {right}")


def read_sample(path, era, kind):
    """Read lazy-booked histograms, validate their consistency and blinding."""
    result = {}
    regions = CR if kind == "Data" else (*CR, SR)
    with uproot.open(path) as root:
        d = root["JMEReview"]
        marker = vector(d, "sample", 2)
        if marker[int(kind == "MC")] <= 0 or marker[int(kind == "Data")] != 0:
            raise ValueError(f"Wrong sample type in {path}")
        if kind == "Data" and any(k.startswith(SR + "_") for k in d.keys(cycle=False)):
            raise ValueError(f"Unexpected observed OS b-jet product in {path}")
        if len(states(era)) == 3:
            result["decision"] = vector(d, "event_decision", 4, optional=True)
        for region in regions:
            for state in states(era):
                prefix = f"{region}_{state}_"
                key = prefix + "yield"
                counts = vector(d, key, 2, optional=True)
                active = key in d
                variance = float(d[key].variances()[1]) if active else 0.
                if not np.isfinite(variance) or variance < 0:
                    raise ValueError(f"Invalid yield variance in {path}:{key}")
                result[region, state, "yield"] = np.array([*counts, variance])
                if kind == "Data":
                    check_counts(counts[0], counts[1], f"{path}:{key}")
                roles = ("dimuon", "tag") if region.endswith("_BJet") else ("dimuon",)
                for role in roles:
                    key = prefix + role
                    h = np.zeros((48, 72))
                    if active or key in d:
                        h, eta, phi = d[key].to_numpy()
                        if not (h.shape == (48, 72) and
                                np.allclose(eta, np.linspace(-2.4, 2.4, 49)) and
                                np.allclose(phi, np.linspace(-np.pi, np.pi, 73))):
                            raise ValueError(f"Unexpected eta-phi axes in {path}:{key}")
                        check_counts(h.sum(), counts[1], f"{path}:{key}")
                    result[region, state, role] = h
                if state == "off":
                    for index, label in enumerate(("raw", "weighted")):
                        probe = vector(d, prefix + "probe_" + label, 4, optional=not active)
                        check_counts(probe.sum(), counts[index], f"{path}:{prefix}probe_{label}")
                        result[region, label] = probe
            if era.startswith("2016"):
                m = vector(d, region + "_migration", 4, optional=True)
                result[region, "migration"] = m
                check_counts(m[0] + m[2:].sum(), result[region, "on", "yield"][0], path)
                check_counts(m[1:].sum(), result[region, "all", "yield"][0], path)
    return result


def ratio(a, b):
    return a / b if b != 0 else ""


def record(tables, hist, era, kind, sample):
    base = {"era": era, "type": kind, "sample": sample}
    if "decision" in hist:
        neither, current, alt, both = hist["decision"]
        total = hist["decision"].sum()
        tables["decisions"].append(dict(base, decision="jet removal" if era in RUN2 else "event veto",
            alternative=states(era)[-1], neither=neither, current_only=current,
            alternative_only=alt, both=both, disagree=current + alt, total=total,
            disagreement_fraction=ratio(current + alt, total)))
    for region in (CR if kind == "Data" else (*CR, SR)):
        row = dict(base, region=region)
        for state in states(era):
            raw, weighted, var = hist[region, state, "yield"]
            for ref in (("off", "on") if state in ("all", "recommended") else ("off",)):
                ref_raw, ref_weight, _ = hist[region, ref, "yield"]
                tables["yields"].append(dict(row, state=state, reference=ref,
                    raw=raw, sumw=weighted, stat=np.sqrt(var), delta_raw=raw-ref_raw,
                    delta_sumw=weighted-ref_weight, fractional_change=ratio(weighted-ref_weight, ref_weight)))
        for label in ("raw", "weighted"):
            p = hist[region, label]
            total = p.sum()
            tables["probe_fractions"].append(dict(row, weighting=label, before_veto=total,
                probe=p[1]+p[3], masked_axis=p[2]+p[3], both=p[3],
                probe_fraction=ratio(p[1]+p[3], total), masked_axis_fraction=ratio(p[2]+p[3], total),
                intersection_fraction=ratio(p[3], total)))
        if (region, "migration") in hist:
            current, alt, same, changed = hist[region, "migration"]
            tables["migrations_2016"].append(dict(row, current_only=current, all_only=alt,
                both_same_jets=same, both_changed_jets=changed))


def plot_maps(path, era, totals):
    """One page per region and jet role. Each row shares one colour scale."""
    with PdfPages(path) as pdf:
        for region in (*CR, SR):
            kinds = ("MC",) if region == SR else ("Data", "MC")
            roles = ("dimuon", "tag") if region.endswith("_BJet") else ("dimuon",)
            for role in roles:
                modes = states(era)
                fig, axes = plt.subplots(len(kinds), len(modes), squeeze=False,
                    figsize=(3.6*len(modes)+1.2, 3.1*len(kinds)+.7), layout="constrained")
                for row, kind in enumerate(kinds):
                    maps = [totals[kind][region, state, role] for state in modes]
                    low = min(0., min(np.min(h) for h in maps))
                    high = max(np.max(h) for h in maps)
                    if low < 0:
                        high = max(high, -low)
                        low = -high
                    for ax, state, h in zip(axes[row], modes, maps):
                        img = ax.imshow(h.T, origin="lower", extent=(-2.4, 2.4, -np.pi, np.pi),
                            interpolation="nearest", aspect="auto", vmin=low, vmax=high or 1.,
                            cmap="RdBu_r" if low < 0 else "viridis")
                        ax.set(xlabel=r"Jet $\eta$", ylabel=r"Jet $\phi$ [rad]", title=f"{kind} · {state}")
                    fig.colorbar(img, ax=list(axes[row]), label="Events / bin" if kind == "Data" else "Weighted events / bin")
                fig.suptitle(f"{era}   {region.replace('_', ' ')}   |   {role} jet   |   11 < m(μμ) < 80 GeV")
                pdf.savefig(fig)
                plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base", type=Path, default=Path("/data6/Users") / os.environ.get("USER", "joonblee")
                   / "SKOutput/Run2UL_v3_Run3_v13/NIsoMuon", help="NIsoMuon directory containing JMEReview")
    p.add_argument("--era", choices=("all", "Run2", "Run3", *RUN2, *RUN3), default="all")
    p.add_argument("--flat-samples", type=Path, help="SKFlatAnalyzer/SampleLists/Run2mc.txt")
    p.add_argument("--nano-samples", type=Path, help="SKNanoAnalyzer/SampleLists/Run3mc.txt")
    p.add_argument("--out", type=Path, default=Path("jet_veto_review"))
    args = p.parse_args()
    eras = {"all": RUN2+RUN3, "Run2": RUN2, "Run3": RUN3}.get(args.era, (args.era,))
    tables = {key: [] for key in ("yields", "probe_fractions", "decisions", "migrations_2016")}
    by_era = {}
    for era in eras:
        sample_list = args.flat_samples if era in RUN2 else args.nano_samples
        if not sample_list or not sample_list.is_file():
            p.error(f"Supply the analyser sample list for {era}")
        totals = {}
        for kind, aliases in samples(era, sample_list).items():
            total = {}
            for alias in aliases:
                prefix = "NIsoMuon_" if era in RUN2 else ""
                path = args.base / "JMEReview" / era / f"{prefix}{alias}.root"
                if not path.is_file():
                    p.error(f"Missing merged {kind} file: {path}")
                hist = read_sample(path, era, kind)
                record(tables, hist, era, kind, alias)
                for key, values in hist.items():
                    if key in total:
                        total[key] += values
                    else:
                        total[key] = values.copy()
            record(tables, total, era, kind, "TOTAL")
            totals[kind] = total
        by_era[era] = totals

    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        if rows:
            with (args.out / f"{name}.csv").open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=rows[0])
                writer.writeheader()
                writer.writerows(rows)
    for era, totals in by_era.items():
        plot_maps(args.out / f"eta_phi_{era}.pdf", era, totals)
    print(f"Wrote tables and {len(eras)} era PDFs to {args.out}")


if __name__ == "__main__":
    main()
