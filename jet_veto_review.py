#!/usr/bin/env python3
"""Summarise the paired NIsoMuon JMEReview outputs and draw jet eta-phi maps.

Read one merged ROOT file per submitted sample or data period. The two sample
lists must come from the analyser checkouts used for production. The same DY
and ttbar alternatives are excluded as in their --jme-review launchers.
--era Run2 or Run3 sums the inputs before calculating ratios and drawing maps.
"""
import argparse
import csv
import os
from pathlib import Path

import numpy as np
import uproot

from collect_jetveto_cutflow import LUMI
from jme_plot_style import cms_root, draw_header, draw_y_title
from plotter import Config, Uncertainty, make_data_graph, make_unc_graph, style_data_graph, style_unc_graph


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
REGION_LABEL = {"OS_LightJet": "OS light-jet", "SS_BJet": "SS b-jet", SR: "OS b-jet"}
STATE_LABEL = {"off": "Veto off", "on": "Nominal veto",
               "all": "Alternative 2016 key", "recommended": "Recommended probe"}


def states(era):
    if era == "Run2" or era.startswith("2016"):
        return ("off", "on", "all")
    if era == "Run3" or era in RUN3:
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


JET_ID_INPUTS = ("muEF", "chEmEF", "neHEF", "neEmEF")


def read_sample(path, era, kind, jet_id=False):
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
                if jet_id and state == "on" and region in CR:
                    for name in JET_ID_INPUTS:
                        key = prefix + name
                        if active and key not in d:
                            raise ValueError(f"Missing {key} in {path}. Rerun JMEReview with the updated analyser.")
                        if key in d:
                            h = d[key]
                            check_counts(h.values(flow=True).sum(), counts[1], f"{path}:{key}")
                            values = np.stack((h.values(), h.variances()))
                            if values.shape != (2, 50) or not np.allclose(
                                h.axis().edges(), np.linspace(0., 1.01, 51)
                            ):
                                raise ValueError(f"Unexpected bins for {path}:{key}")
                        else:
                            values = np.zeros((2, 50))
                        result[region, state, name] = values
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


def add_histograms(total, hist):
    for key, value in hist.items():
        if key in total:
            total[key] += value
        else:
            total[key] = value.copy()


def record(tables, hist, era, kind, sample, decision_eras):
    base = {"era": era, "type": kind, "sample": sample}
    if "decision" in hist:
        neither, current, alt, both = hist["decision"]
        total = hist["decision"].sum()
        tables["decisions"].append(dict(base, decision="jet removal" if era in (*RUN2, "Run2") else "event veto",
            covered_eras=",".join(decision_eras),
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
            tables["migrations_2016"].append(dict(row, covered_eras=",".join(decision_eras),
                current_only=current, all_only=alt,
                both_same_jets=same, both_changed_jets=changed))


def plot_maps(path, era, totals):
    """One page per region and jet role. Each row shares one colour scale."""
    ROOT = cms_root()
    canvas = ROOT.TCanvas("jet_maps", "", 1500, 820)
    canvas.Print(str(path) + "[")
    for region in (*CR, SR):
        kinds = ("MC",) if region == SR else ("Data", "MC")
        roles = ("dimuon", "tag") if region.endswith("_BJet") else ("dimuon",)
        modes = states(era)
        for role in roles:
            canvas.Clear()
            canvas.Divide(len(modes), len(kinds))
            objects = []
            for row, kind in enumerate(kinds):
                maps = [totals[kind][region, state, role] for state in modes]
                low = min(0., min(h.min() for h in maps))
                high = max(-low, max(h.max() for h in maps)) or 1.
                for col, (state, values) in enumerate(zip(modes, maps)):
                    pad = canvas.cd(1 + row * len(modes) + col)
                    pad.SetLeftMargin(.15)
                    pad.SetRightMargin(.18)
                    pad.SetTopMargin(.18)
                    pad.SetBottomMargin(.17)
                    nx, ny = values.shape
                    title = ";Jet pseudorapidity;"
                    h = ROOT.TH2D(f"h_{row}_{col}", title, nx, -2.4, 2.4, ny, -np.pi, np.pi)
                    h.SetDirectory(0)
                    for x, y in zip(*np.nonzero(values)):
                        h.SetBinContent(int(x)+1, int(y)+1, float(values[x,y]))
                    h.SetMinimum(-high if low < 0 else 0.)
                    h.SetMaximum(high)
                    h.GetXaxis().CenterTitle()
                    h.Draw("COLZ")
                    objects.append(draw_y_title(ROOT, pad, "Jet azimuth [rad]"))
                    objects.append(draw_header(
                        ROOT, pad, era, f"{REGION_LABEL[region]}, {role}, {kind}: {STATE_LABEL[state]}",
                        1000 * LUMI.get(era, 0.),
                    ))
                    objects.append(h)
            canvas.Print(str(path))
    canvas.Print(str(path) + "]")
    canvas.Close()


def plot_jet_id(path, era, totals):
    ROOT = cms_root()
    canvas = ROOT.TCanvas("jet_id_inputs", "", 1240, 1080)
    cfg = Config(era=era)
    lumi_pb = 1000 * LUMI.get(era, 0.)
    canvas.Print(str(path) + "[")
    for region in CR:
        canvas.Clear()
        canvas.Divide(2, 2, .008, .016)
        objects = []
        for panel, name in enumerate(JET_ID_INPUTS, start=1):
            canvas.cd(panel)
            main = ROOT.TPad(f"main_{panel}", "", 0., .32, 1., 1.)
            lower = ROOT.TPad(f"ratio_{panel}", "", 0., 0., 1., .32)
            for pad, top, bottom in ((main, .18, .025), (lower, .04, .36)):
                pad.SetLeftMargin(.17)
                pad.SetRightMargin(.06)
                pad.SetTopMargin(top)
                pad.SetBottomMargin(bottom)
                pad.Draw()
            main.cd()
            histograms = {}
            for kind in ("Data", "MC"):
                values, variances = totals[kind][region, "on", name]
                hist = ROOT.TH1D(f"id_{kind}_{panel}", "", 50, 0., 1.01)
                hist.SetDirectory(0)
                for b, (value, variance) in enumerate(zip(values, variances), start=1):
                    hist.SetBinContent(b, float(value))
                    hist.SetBinError(b, float(np.sqrt(variance)))
                histograms[kind] = hist
            data, mc = histograms["Data"], histograms["MC"]
            errors = [mc.GetBinError(b) for b in range(1, 51)]
            band = make_unc_graph(ROOT, mc, Uncertainty(errors, errors), "jet_id_stat")
            style_unc_graph(ROOT, band, "stat")
            observed = make_data_graph(ROOT, cfg, "events", lumi_pb, data, mc)
            style_data_graph(ROOT, observed, cfg)
            high = max(h.GetBinContent(b) + h.GetBinError(b)
                       for h in (data, mc) for b in range(1, 51))
            low = min(mc.GetBinContent(b) - mc.GetBinError(b) for b in range(1, 51))
            frame = main.DrawFrame(0., min(0., 1.15 * low), 1.01, 1.4 * max(high, 1.))
            frame.GetXaxis().SetLabelSize(0)
            mc.SetLineColor(ROOT.kBlue + 1)
            mc.SetLineWidth(2)
            mc.Draw("HIST SAME")
            band.Draw("E2 SAME")
            observed.Draw("PZ SAME")
            legend = ROOT.TLegend(.53, .61, .93, .79)
            legend.SetBorderSize(0)
            legend.SetFillStyle(0)
            legend.SetTextFont(42)
            legend.AddEntry(observed, "Data", "lep")
            legend.AddEntry(band, "Background MC (stat.)", "f")
            overflow_key = ROOT.TMarker(0., 0., 22)
            overflow_key.SetMarkerSize(.65)
            if any(data.GetBinContent(b) > 2 * mc.GetBinContent(b) > 0 for b in range(1, 51)):
                legend.AddEntry(overflow_key, "Data / MC > 2", "p")
            legend.Draw()
            objects.extend((main, lower, data, mc, frame, band, observed, legend, overflow_key,
                            draw_y_title(ROOT, main, "Events / bin", .052),
                            draw_header(ROOT, main, era, f"{REGION_LABEL[region]}, dimuon jet", lumi_pb)))
            main.RedrawAxis()

            lower.cd()
            ratio_frame = lower.DrawFrame(0., 0., 1.01, 2.)
            ratio_frame.GetXaxis().SetTitle(name)
            ratio_frame.GetXaxis().CenterTitle()
            ratio_frame.GetXaxis().SetTitleSize(.12)
            ratio_frame.GetXaxis().SetLabelSize(.10)
            ratio_frame.GetYaxis().SetLabelSize(.09)
            ratio_frame.GetYaxis().SetNdivisions(504)
            ratio = ROOT.TGraphAsymmErrors()
            ratio_band = ROOT.TGraphAsymmErrors()
            overflow = ROOT.TGraph()
            for b, mc_error in enumerate(errors, start=1):
                expectation = mc.GetBinContent(b)
                if expectation <= 0:
                    continue
                x = mc.GetBinCenter(b)
                half_width = .5 * mc.GetBinWidth(b)
                index = ratio_band.GetN()
                ratio_band.SetPoint(index, x, 1.)
                ratio_band.SetPointError(index, half_width, half_width,
                                         mc_error / expectation, mc_error / expectation)
                value = data.GetBinContent(b) / expectation
                if value > 2.:
                    overflow.SetPoint(overflow.GetN(), x, 1.86)
                else:
                    error = data.GetBinError(b) / expectation
                    index = ratio.GetN()
                    ratio.SetPoint(index, x, value)
                    ratio.SetPointError(index, 0., 0., error, error)
            style_unc_graph(ROOT, ratio_band, "stat")
            style_data_graph(ROOT, ratio, cfg)
            if ratio_band.GetN():
                ratio_band.Draw("E2 SAME")
            unity = ROOT.TLine(0., 1., 1.01, 1.)
            unity.SetLineStyle(2)
            unity.Draw()
            if ratio.GetN():
                ratio.Draw("PZ SAME")
            if overflow.GetN():
                overflow.SetMarkerStyle(22)
                overflow.SetMarkerSize(.65)
                overflow.Draw("P SAME")
            objects.extend((ratio_frame, ratio_band, unity, ratio, overflow,
                            draw_y_title(ROOT, lower, "Data / MC", .105)))
            lower.RedrawAxis()
        canvas.Print(str(path))
        canvas.Clear()
    canvas.Print(str(path) + "]")
    canvas.Close()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base", type=Path, default=Path("/data6/Users") / os.environ.get("USER", "joonblee")
                   / "SKOutput/Run2UL_v3_Run3_v13/NIsoMuon", help="NIsoMuon directory containing JMEReview")
    p.add_argument("--era", choices=("all", "Run2", "Run3", *RUN2, *RUN3), default="all",
                   help="Run2 or Run3 combines four eras; all retains individual eras")
    p.add_argument("--flat-samples", type=Path, help="SKFlatAnalyzer/SampleLists/Run2mc.txt")
    p.add_argument("--nano-samples", type=Path, help="SKNanoAnalyzer/SampleLists/Run3mc.txt")
    p.add_argument("--out", type=Path, default=Path("jet_veto_review"))
    p.add_argument("--skim", action="store_true", help="Read merged Skim_NIsoMuon files")
    p.add_argument("--jet-id", action="store_true", help="Also plot the four dimuon-jet ID inputs in the CRs")
    args = p.parse_args()
    eras = {"all": RUN2+RUN3, "Run2": RUN2, "Run3": RUN3}.get(args.era, (args.era,))
    tables = {key: [] for key in ("yields", "probe_fractions", "decisions", "migrations_2016")}
    groups = {args.era: eras} if args.era in ("Run2", "Run3") else {era: (era,) for era in eras}
    by_era = {}
    for period, members in groups.items():
        by_sample = {"Data": {}, "MC": {}}
        coverage = {"Data": {}, "MC": {}}
        for era in members:
            sample_list = args.flat_samples if era in RUN2 else args.nano_samples
            if not sample_list or not sample_list.is_file():
                p.error(f"Supply the analyser sample list for {era}")
            for kind, aliases in samples(era, sample_list).items():
                for alias in aliases:
                    prefix = "Skim_NIsoMuon_" if args.skim else ("NIsoMuon_" if era in RUN2 else "")
                    path = args.base / "JMEReview" / era / f"{prefix}{alias}.root"
                    if not path.is_file():
                        p.error(f"Missing merged {kind} file: {path}")
                    hist = read_sample(path, era, kind, jet_id=args.jet_id)
                    if period == "Run2" and not era.startswith("2016"):
                        # The only change in the Run 2 alternative is the 2016 map key.
                        hist.update({(key[0], "all", key[2]): values
                                     for key, values in hist.items()
                                     if isinstance(key, tuple) and len(key) == 3 and key[1] == "on"})
                    add_histograms(by_sample[kind].setdefault(alias, {}), hist)
                    if "decision" in hist:
                        coverage[kind].setdefault(alias, set()).add(era)
        totals = {}
        for kind, histograms in by_sample.items():
            total = {}
            for alias, hist in histograms.items():
                record(tables, hist, period, kind, alias, sorted(coverage[kind].get(alias, ())))
                add_histograms(total, hist)
            covered = sorted({era for eras in coverage[kind].values() for era in eras})
            record(tables, total, period, kind, "TOTAL", covered)
            totals[kind] = total
        by_era[period] = totals

    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        if rows:
            with (args.out / f"{name}.csv").open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=rows[0])
                writer.writeheader()
                writer.writerows(rows)
    for era, totals in by_era.items():
        plot_maps(args.out / f"eta_phi_{era}.pdf", era, totals)
        if args.jet_id:
            plot_jet_id(args.out / f"jet_id_{era}.pdf", era, totals)
    print(f"Wrote tables and {len(eras)} era PDFs to {args.out}")


if __name__ == "__main__":
    main()
