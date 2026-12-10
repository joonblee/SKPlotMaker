#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unified PyROOT plotter for NIsoMuon dimuon-mass and object-validation distributions.

Optional top-pT study: --top-pt-reweight replaces only ttbar, including its
RunSyst/RunXSecSyst templates, from BASE/TopPtReweight. Other predictions and
the nominal QCD-MC normalisation are retained; DD backgrounds are not refitted.
Output filenames gain _TopPtReweight. See topptreweight_comparison.py for overlays.
Comparison overlays show nominal Asimov Poisson errors and reweighted markers without errors.
Use --tt-norm 0.9 to scale ttbar yields and uncertainties by 0.9 while retaining
the nominal QCD-MC normalisation. Output filenames gain _TTNorm0p9.

Opt-in --dy-shape-model linear reads the AN closure trend from DYAux, adds a
common shape-only prefit band, and uses a DY lnN --dy-norm-prior (default 1.5)
in place of legacy NFStat/NFModel. Requires dimuon_mass, OS BJet, 11--80 GeV.
This plot retains signed display/source bins; the fit applies its existing
physical boundary after integrating each fit bin and normalises again there.

Revision 2 updates:
  - for the dimuon-mass data-driven DY estimate, reads LightJetStat from the
    nominal histogram Sumw2 errors and NFStat/NFModel from DYAux metadata in
    NIsoMuon_DYJets_est.root; no NF-mode DY RunSyst templates are required
  - checks every required systematic variation separately for each applicable
    process and selected era; --strict aborts when any required template is missing
  - matches the counting-model correlations: PU/muon ID/muon scale are shared
    within each run; JES/JER/muon trigger and data-driven statistics are
    era-specific; BTV correlated terms are shared within Run2/Run3;
    luminosity uses the same multiyear Cholesky components as Combine
  - follows the final counting-model theory treatment for tt/ST only:
    symmetric-Hessian PDF, shared alphaS, and separate muF/muR nuisances
  - treats data-driven QCD shape as a symmetric absolute-yield uncertainty
    and sums QCDStat/ derivative histograms before covariance propagation; data-driven DY remains
    constant NF + NFStat + LightJetStat
  - accepts SS covariance status 2 or 3, including boundary solutions, using
    Minuit2's positive-definite regularisation where needed
  - audits the stored low-mass data anchor and selected MC transport or data-low method;
    fitted QCD is never normalised again by the plotter
  - --qcd-normalisation-diagnostics reports native-bin SS-fit closure, mass-dependent
    MC OS/SS ratios and OS residuals in JSON, without refitting or rescaling DD QCD
  - derives blinded mass QCD-MC validation normalisation from native 5--9 GeV
    bins, independently of plotting edges; no high-mass OS data enter this factor
  - keeps event-yield and differential-cross-section normalisations only
  - retains the manual cumulative-TH1 stack used to avoid ROOT THStack painting
    crashes in some CMSSW/PyROOT releases
  - --data-period F/G/H selects 2016postVFP SingleMuon data and scales full-era
    predictions and their uncertainties by certified period/full-era luminosity;
    DD predictions reuse the full-era estimates, without a period-specific refit

Run with no arguments to print the detailed instructions:

    python3 plotter.py

Typical examples:

    python3 plotter.py --era Run2
    python3 plotter.py --era Run3 --variable all
    python3 plotter.py --era Run2 --blind
    python3 plotter.py --era 2018 --qcd-method mc --no-qcd-normalise
    python3 plotter.py --era 2018 --uncertainty syst+stat --strict
    python3 plotter.py --era Run2 --signal-scale 1000

Dimuon Mass

    for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix Run2 Run3 Run2+3; do python3 plotter.py --era ${era} --blind --variable dimuon_mass --uncertainty syst+stat --draw-signal --xmax 80 --signal-scale 0.01 --ymin 0.01; done
    python3 plotter.py --era 2016preVFP  --varialbe dimuon_mass --uncertainty syst+stat --draw-signal --xmax 80 --ymin 0.01 --signal-scale 0.01

Validation plots
    for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix Run2 Run3 Run2+3; do python3 plotter.py --qcd-method mc --dy-method mc --era ${era} --blind --variable all --ymin 0.5; done
    for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix Run2 Run3 Run2+3; do python3 plotter.py --qcd-method mc --dy-method mc --era ${era} --unblind --variable all --ymin 0.5 --dimuon-sign ss; done
    for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix Run2 Run3 Run2+3; do python3 plotter.py --qcd-method mc --dy-method mc --era ${era} --unblind --variable all --ymin 0.5 --jet-flavour light-jet; done
"""

from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path
import math
import os
import re
import sys
from array import array
from dataclasses import dataclass, field, replace
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from qcd_common_transfer import (
    COMMON_STAT_SCHEMA, COMMON_STAT_TREATMENT, combine_qcd_stat_components,
    COMMON_MC_METHODS, SHARED_STAT_SCHEMA, SHARED_STAT_TREATMENT, validate_common_low_data,
    qcd_stat_components, validate_common_transfer, transfer_method_label,
    POSTVFP_DATA_LUMI_FB, POSTVFP_MC_LUMI_FB, POSTVFP_LUMI_SOURCE,
)



QCD_STAT_SCHEMA = "NPS26009_QCDStat_v2"
QCD_STAT_PATH = "QCDStat/metadata"
QCD_STAT_TREATMENT = "linear_bound_unknown_nf_fit_correlation"
QCD_STAT_BASIS = (["CentralYield"] + [f"FitGradient_{i}" for i in range(5)]
                  + ["NFGradient_low_transfer", "NFGradient_mc_double_ratio"])
QCD_TRANSFER_LOW_WINDOW = (5.0, 9.0)


def qcd_transfer_factors(transfer, era=None):
    """Audit the producer's selected transport; missing method means the default."""
    method = transfer.get("method", "mc-double-ratio")
    if method not in (*COMMON_MC_METHODS, "mc-double-ratio", "data-low"):
        raise ValueError(f"Unsupported QCD transfer method: {method}")
    primitive = transfer["primitive"]
    def value(name):
        result = float(primitive[name]["value"])
        if not math.isfinite(result) or result <= 0.0:
            raise ValueError(f"Invalid QCD transfer primitive {name}.")
        return result
    data_low = value("data_os_low") / value("data_ss_low")
    mc_low = value("mc_os_low") / value("mc_ss_low")
    mc_high = value("mc_os_high") / value("mc_ss_high")
    double_ratio = mc_high / mc_low
    common = validate_common_transfer(transfer, era) if method in COMMON_MC_METHODS else None
    if method == "run-shared":
        data_low = validate_common_low_data(transfer, common["group"], era)["ratio"]
    applied_ratio = (common["double_ratio"] if common else
                     double_ratio if method == "mc-double-ratio" else 1.0)
    for key, expected in (("low_transfer", data_low),
                          ("mc_double_ratio", applied_ratio),
                          ("high_transfer", data_low * applied_ratio)):
        if not math.isclose(transfer[key], expected, rel_tol=1e-10):
            raise ValueError(f"QCD {key} disagrees with its data/MC primitive inputs.")
    if method == "data-low" and transfer["double_ratio_variance"] != 0.0:
        raise ValueError("Data-low QCD transfer must not include MC transport variance.")
    if "measured_mc_double_ratio" in transfer and not math.isclose(
            transfer["measured_mc_double_ratio"], double_ratio, rel_tol=1e-10):
        raise ValueError("QCD measured MC double ratio disagrees with its primitive inputs.")
    return data_low, mc_low, mc_high

def validate_qcd_stat_metadata(metadata, era=None, template_path=None):
    method = metadata.get("transfer_statistics", {}).get("method")
    schema, treatment = {
        "run-shared": (SHARED_STAT_SCHEMA, SHARED_STAT_TREATMENT),
        "run-common": (COMMON_STAT_SCHEMA, COMMON_STAT_TREATMENT),
    }.get(method, (QCD_STAT_SCHEMA, QCD_STAT_TREATMENT))
    if metadata.get("schema") != schema:
        raise ValueError("Missing/obsolete QCD statistical metadata; rerun qcd_bkg_estimation.py in ss-data mode.")
    if metadata.get("treatment") != treatment:
        raise ValueError("Unsupported QCD statistical treatment.")
    if era is not None and metadata.get("era") != era:
        raise ValueError("QCD statistical metadata belong to a different era.")
    if template_path is not None and metadata.get("template_path") != template_path:
        raise ValueError("QCD statistical metadata belong to a different histogram.")
    fit = metadata["fit"]
    if (fit.get("model") != "power_exp_logistic" or fit.get("coordinates") != "log(A),shape"
            or not fit.get("usable", fit.get("reliable"))
            or fit.get("covariance_status") not in (2, 3)):
        raise ValueError("Usable SS central-fit covariance (status 2 or 3) is required for QCD statistics.")
    p, c = fit["parameters"], fit["covariance"]
    if len(p) != 5 or len(c) != 5 or any(len(row) != 5 for row in c):
        raise ValueError("Invalid QCD fit covariance dimensions.")
    if not all(math.isfinite(v) for v in p + [v for row in c for v in row]):
        raise ValueError("Non-finite QCD fit parameters/covariance.")
    if p[4] <= 0 or any(c[i][i] < 0 for i in range(5)):
        raise ValueError("Invalid QCD fit width/variance.")
    if any(not math.isclose(c[i][j], c[j][i], rel_tol=1e-8, abs_tol=1e-15)
           for i in range(5) for j in range(5)):
        raise ValueError("Asymmetric QCD fit covariance.")
    transfer = metadata["transfer_statistics"]
    if not transfer.get("complete"):
        raise ValueError("Incomplete QCD transfer statistics; DYAux/NF_aMC is required.")
    for key in ("low_transfer", "mc_double_ratio", "high_transfer", "low_variance", "double_ratio_variance"):
        if not math.isfinite(transfer[key]) or transfer[key] < 0:
            raise ValueError("Invalid QCD transfer statistics.")
    if transfer["low_transfer"] <= 0 or transfer["mc_double_ratio"] <= 0:
        raise ValueError("Non-positive QCD transfer factor.")
    if not math.isclose(transfer["high_transfer"], transfer["low_transfer"] * transfer["mc_double_ratio"], rel_tol=1e-10):
        raise ValueError("Inconsistent low/high QCD transfer factors.")
    qcd_transfer_factors(transfer, metadata.get("era"))
    if metadata.get("basis") != QCD_STAT_BASIS:
        raise ValueError("Missing/obsolete QCD derivative basis; regenerate the SS ROOT file.")
    return metadata


def read_qcd_stat_inputs(root_file, era=None, template_path=None):
    """Read producer-written derivatives and covariance; never reconstruct/refit f(m)."""
    obj = root_file.Get(QCD_STAT_PATH) if root_file else None
    if not obj or not hasattr(obj, "GetString"):
        raise ValueError("Missing QCDStat/metadata; regenerate this era's NIsoMuon_SS_fit.root.")
    metadata = validate_qcd_stat_metadata(json.loads(str(obj.GetString())), era, template_path)
    native = root_file.Get(metadata["template_path"])
    if not native or not hasattr(native, "GetNbinsX"):
        raise ValueError("Missing QCD central histogram.")
    basis = [root_file.Get("QCDStat/" + name) for name in QCD_STAT_BASIS]
    n, axis = native.GetNbinsX(), native.GetXaxis()
    for name, hist in zip(QCD_STAT_BASIS, basis):
        if not hist or not hasattr(hist, "GetNbinsX") or hist.GetNbinsX() != n:
            raise ValueError("Missing/incompatible QCDStat/" + name + "; regenerate the SS ROOT file.")
        other = hist.GetXaxis()
        for ibin in range(1, n + 1):
            if (not math.isclose(other.GetBinLowEdge(ibin), axis.GetBinLowEdge(ibin), rel_tol=0, abs_tol=1e-9)
                    or not math.isfinite(float(hist.GetBinContent(ibin)))):
                raise ValueError("Invalid QCDStat/" + name + " bins.")
            if name == "CentralYield" and not math.isclose(float(hist.GetBinContent(ibin)),
                    float(native.GetBinContent(ibin)), rel_tol=1e-5, abs_tol=1e-280):
                raise ValueError(
                    f"QCD statistical basis disagrees with the nominal template: bin={ibin}, "
                    f"mass=[{axis.GetBinLowEdge(ibin):.17g},{axis.GetBinUpEdge(ibin):.17g}] GeV, "
                    f"CentralYield={float(hist.GetBinContent(ibin)):.17g}, "
                    f"nominal={float(native.GetBinContent(ibin)):.17g}. "
                    "Identify this discrepancy before regenerating matching files."
                )
        if not math.isclose(other.GetBinUpEdge(n), axis.GetBinUpEdge(n), rel_tol=0, abs_tol=1e-9):
            raise ValueError("Incompatible QCDStat/" + name + " axis.")
    return metadata, native, basis


def read_qcd_stat_metadata(root_file, era=None, template_path=None):
    # Preflight validates all required ROOT objects before old cards are removed.
    return read_qcd_stat_inputs(root_file, era, template_path)[0]


def qcd_transfer_windows(inputs):
    """Read production endpoints; legacy files expose their support via NF derivatives."""
    metadata, native, basis = inputs
    recorded = metadata["transfer_statistics"].get("windows")
    if recorded is not None:
        result = [tuple(float(v) for v in recorded[key]) for key in ("low", "high")]
        if any(len(w) != 2 or not all(math.isfinite(v) for v in w) or w[0] >= w[1]
               for w in result) or result[0][1] > result[1][0]:
            raise ValueError("Invalid production QCD transfer windows.")
        return result, "production metadata"
    axis = native.GetXaxis()
    low_bins, high_bins = [], []
    for i in range(1, native.GetNbinsX() + 1):
        if basis[-1].GetBinContent(i) > 0:
            high_bins.append(i)
        elif basis[-2].GetBinContent(i) > 0:
            low_bins.append(i)
    if not low_bins or not high_bins:
        raise ValueError("Cannot infer legacy QCD low/high support from NF derivatives.")
    result = [(float(axis.GetBinLowEdge(indices[0])), float(axis.GetBinUpEdge(indices[-1])))
              for indices in (low_bins, high_bins)]
    return result, "legacy NF-derivative support (calibration endpoints not recorded)"


def qcd_diagnostic_count(hist, low, high):
    """Integrate event counts on aligned native edges, never display densities."""
    actual = whole_bin_window(hist, low, high)
    if any(not math.isclose(a, b, rel_tol=0, abs_tol=1e-8)
           for a, b in zip(actual, (low, high))):
        raise ValueError(f"QCD diagnostic window [{low:g},{high:g}] is not on native histogram edges.")
    axis = hist.GetXaxis()
    first, last = axis.FindFixBin(low + 1e-8), axis.FindFixBin(high - 1e-8)
    return math.fsum(float(hist.GetBinContent(i)) for i in range(first, last + 1))


def qcd_normalisation_diagnostic_row(inputs, histograms, low, high, cfg):
    """Decompose yields from stored templates; OS observations obey plot blinding."""
    transfer = inputs[0]["transfer_statistics"]
    count = lambda key: qcd_diagnostic_count(histograms[key], low, high)
    ratio = lambda a, b: a / b if b > 0 else None
    dd = qcd_diagnostic_count(inputs[1], low, high)
    if transfer.get("method", "mc-double-ratio") == "data-low":
        fit = dd / transfer["low_transfer"]
    else:
        # dY/dt = I_low + k I_high, dY/dk = t I_high.
        fit_high = qcd_diagnostic_count(inputs[2][-1], low, high) / transfer["low_transfer"]
        fit_low = (qcd_diagnostic_count(inputs[2][-2], low, high)
                   - transfer["mc_double_ratio"] * fit_high)
        fit = fit_low + fit_high
    ss_data, ss_top, ss_others = count("SS_data"), count("SS_Top"), count("SS_Others")
    ss_residual = ss_data - ss_top - ss_others
    mc_ss, mc_os = count("SS_QCD"), count("OS_QCD")
    result = dict(low=low, high=high, qcd_dd=dd, ss_fit=fit,
                  ss_data=ss_data, ss_top=ss_top, ss_others=ss_others,
                  ss_residual=ss_residual, ss_fit_over_residual=ratio(fit, ss_residual),
                  qcd_mc_ss=mc_ss, qcd_mc_os=mc_os, mc_os_ss=ratio(mc_os, mc_ss),
                  ss_fit_over_mc=ratio(fit, mc_ss), effective_transfer=ratio(dd, fit),
                  dd_over_mc=ratio(dd, mc_os),
                  ss_top_minus_tt_st=ss_top - count("SS_tt") - count("SS_ST"),
                  os_top_minus_tt_st=count("OS_Top") - count("OS_tt") - count("OS_ST"))
    # Never sum observed OS bins in a window intersecting the blinded interval.
    hidden = cfg.blind and low < cfg.blind_high and high > cfg.blind_low
    result["os_data_blinded"] = hidden
    if not hidden:
        data = count("OS_data")
        top, others, dy = count("OS_Top"), count("OS_Others"), count("OS_DY")
        residual = data - top - others - dy
        plot_residual = data - count("OS_tt") - count("OS_ST") - others - dy
        result.update(os_data=data, os_top=top, os_others=others, os_dy=dy,
                      os_residual=residual, os_plot_residual=plot_residual,
                      residual_os_ss=ratio(residual, ss_residual),
                      dd_over_os_residual=ratio(dd, residual),
                      required_dd_scale=ratio(residual, dd),
                      required_mc_scale=ratio(residual, mc_os),
                      required_transfer=ratio(residual, fit))
    return result


def write_qcd_normalisation_diagnostics(ROOT, cfg, years, qcd_factor):
    """Read-only per-era diagnosis using producer subtraction and stored fits."""
    if not is_mass_variable(cfg) or cfg.jet_mode != "bjet" or cfg.dilepton_sign != "OS":
        raise ValueError("--qcd-normalisation-diagnostics requires BJet OS dimuon_mass.")
    diagnostic_cfg = replace(cfg, qcd_method="data-driven", dy_method="data-driven")
    report = dict(era=cfg.era, blind=cfg.blind, plot_qcd_method=cfg.qcd_method,
                  plot_qcd_mc_scale=qcd_factor if cfg.qcd_method == "mc" else None,
                  subtraction="OS: Top + DY DD + Others; SS: Top + Others",
                  notes=["Event counts on native bins; no refit or change to prediction.",
                         "required_* values are closure diagnostics, never applied scale factors.",
                         "DD/MC = (SS fit/SS MC) * (effective transfer/local MC OS/SS).",
                         "Low-mass DD/OS residual = SS-fit/SS-residual when anchor inputs match."],
                  years={})
    for year in years:
        filename = process_file(diagnostic_cfg, year, "QCD", -1, "", [])
        f = ROOT.TFile.Open(filename, "READ")
        try:
            if not f or f.IsZombie():
                raise ValueError(f"Cannot open {filename}")
            inputs = read_qcd_stat_inputs(f, year, hist_path(cfg, base_region(cfg)))
            windows, window_source = qcd_transfer_windows(inputs)
            if cfg.blind and windows[0][0] < cfg.blind_high and windows[0][1] > cfg.blind_low:
                raise ValueError("QCD diagnostic calibration window intersects the blinded OS-data interval.")
            histograms = {}
            for sign in ("OS", "SS"):
                region_cfg = replace(diagnostic_cfg, dilepton_sign=sign)
                for proc in ("data", "tt", "ST", "Others", "Top", "QCD", "DY"):
                    if proc == "DY" and sign == "SS":
                        continue
                    if proc == "Top":
                        source = os.path.join(root_dir_for_year(cfg, year), "NIsoMuon_Top.root")
                    else:
                        source_cfg = replace(region_cfg, qcd_method="mc")
                        source = process_file(source_cfg, year, proc, -1, "", [])
                    hist, error = read_hist(ROOT, source, hist_path(region_cfg, base_region(region_cfg)))
                    if error:
                        raise ValueError(error)
                    histograms[sign + "_" + proc] = hist
            transfer = inputs[0]["transfer_statistics"]
            selected = [windows[0], windows[1]]
            edges = sorted({windows[1][0], windows[1][1],
                            *(v for v in (20., 30.) if windows[1][0] < v < windows[1][1])})
            if len(edges) > 2:
                selected.extend(zip(edges, edges[1:]))
            rows = [qcd_normalisation_diagnostic_row(inputs, histograms, *w, cfg) for w in selected]
            anchor = rows[0]
            current = dict(data_ss_low=anchor["ss_residual"], mc_ss_low=anchor["qcd_mc_ss"],
                           mc_os_low=anchor["qcd_mc_os"], mc_ss_high=rows[1]["qcd_mc_ss"],
                           mc_os_high=rows[1]["qcd_mc_os"])
            if not anchor["os_data_blinded"]:
                current["data_os_low"] = anchor["os_residual"]
            comparisons = {key: dict(stored=transfer["primitive"][key]["value"], current=value,
                                    difference=value - transfer["primitive"][key]["value"])
                           for key, value in current.items()}
            report["years"][year] = dict(windows=windows, window_source=window_source,
                fit_model=inputs[0]["fit"]["model"], fit_range=inputs[0].get("fit_range"),
                transfer=transfer, stored_vs_current_anchor_inputs=comparisons, rows=rows)
            print(f"[qcd-norm-diag] {year}: method={transfer_method_label(transfer.get('method', 'mc-double-ratio'))}, "
                  f"windows={windows} ({window_source})")
            fmt = lambda value: "undefined(non-positive denominator)" if value is None else f"{value:.6g}"
            for row in rows:
                os_residual = "blinded" if row["os_data_blinded"] else fmt(row["os_residual"])
                os_ss = "blinded" if row["os_data_blinded"] else fmt(row["residual_os_ss"])
                closure = "blinded" if row["os_data_blinded"] else fmt(row["required_dd_scale"])
                print(f"[qcd-norm-diag] {year} {row['low']:g}--{row['high']:g} GeV: "
                      f"DD={row['qcd_dd']:.6g}, SS-fit={row['ss_fit']:.6g}, "
                      f"SS-residual={row['ss_residual']:.6g}, OS-residual={os_residual}, "
                      f"residual OS/SS={os_ss}, SS-fit/SS-data-sub={fmt(row['ss_fit_over_residual'])}, "
                      f"SS-fit/SS-MC={fmt(row['ss_fit_over_mc'])}, "
                      f"T={fmt(row['effective_transfer'])}, local R_MC={fmt(row['mc_os_ss'])}, "
                      f"DD/MC={fmt(row['dd_over_mc'])}, "
                      f"OS-residual/DD={closure}")
            for key, comparison in comparisons.items():
                if not math.isclose(comparison["stored"], comparison["current"], rel_tol=1e-6, abs_tol=1e-6):
                    print(f"[qcd-norm-diag] {year}: stored/current {key} mismatch: {comparison}")
        finally:
            if f:
                f.Close()
    os.makedirs(cfg.output_dir, exist_ok=True)
    path = os.path.join(cfg.output_dir, f"{cfg.era}_qcd_normalisation_diagnostics_"
                        f"{'blind' if cfg.blind else 'unblind'}_{cfg.qcd_method}.json")
    with open(path, "w", encoding="utf-8") as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write("\n")
    print(f"[qcd-norm-diag] wrote {path}")


def whole_bin_window(hist, low, high):
    axis, n = hist.GetXaxis(), hist.GetNbinsX()
    low, high = max(low, axis.GetXmin()), min(high, axis.GetXmax())
    if high <= low:
        raise ValueError("Empty QCD statistical window.")
    eps = 1e-9 * max(1.0, high - low)
    first = max(1, min(n, axis.FindFixBin(low + eps)))
    last = max(1, min(n, axis.FindFixBin(high - eps)))
    return float(axis.GetBinLowEdge(first)), float(axis.GetBinUpEdge(last))


def qcd_root_window_statistics(inputs, low, high, nominal=None):
    """Sum derivatives first, then propagate covariance over whole native bins."""
    metadata, native, basis = inputs
    if not (math.isfinite(low) and math.isfinite(high) and low < high):
        raise ValueError("Invalid QCD statistical window edges.")
    low, high = whole_bin_window(native, low, high)
    axis, n = native.GetXaxis(), native.GetNbinsX()
    eps = 1e-9 * max(1.0, high - low)
    first = max(1, min(n, axis.FindFixBin(low + eps)))
    last = max(1, min(n, axis.FindFixBin(high - eps)))
    values = [math.fsum(float(hist.GetBinContent(i)) for i in range(first, last + 1))
              for hist in basis]
    central, gradient = values[0], values[1:6]
    covariance, transfer = metadata["fit"]["covariance"], metadata["transfer_statistics"]
    terms = [gradient[i] * covariance[i][j] * gradient[j] for i in range(5) for j in range(5)]
    variance = math.fsum(terms)
    if not math.isfinite(variance) or variance < -1e-10 * max(math.fsum(map(abs, terms)), 1e-300):
        raise ValueError("Invalid propagated QCD fit variance.")
    if nominal is not None and not math.isclose(central, nominal, rel_tol=1e-5, abs_tol=1e-280):
        raise ValueError("QCD statistical basis disagrees with the nominal template; regenerate matching files.")
    fit = math.sqrt(max(variance, 0.0))
    components = qcd_stat_components(transfer, values[6], values[7], fit)
    nf = components["sigma_nf_stat"]
    if not all(math.isfinite(v) for v in (central, nf, fit, components["sigma_stat_bound"])):
        raise ValueError("Non-finite propagated QCD statistics.")
    return dict(central=central, sigma_fit_stat=fit, gradient=gradient,
                **components, stat_quadrature_assuming_independent=math.hypot(nf, fit),
                covariance_status=metadata["fit"]["covariance_status"],
                covariance_regularised=(metadata["fit"]["covariance_status"] == 2),
                boundary_parameters=list(metadata["fit"].get("boundary_parameters", [])),
                treatment=metadata["treatment"], effective_low=low, effective_high=high)


RUN2_ERAS: Tuple[str, ...] = ("2016preVFP", "2016postVFP", "2017", "2018")
RUN3_ERAS: Tuple[str, ...] = ("2022", "2022EE", "2023", "2023BPix")
RUN2_LUMI_LABEL_FB = 138
RUN3_LUMI_LABEL_FB = 62
YEARS: Tuple[str, ...] = RUN2_ERAS + RUN3_ERAS
ERA_GROUPS: Dict[str, Tuple[str, ...]] = {
    **{era: (era,) for era in YEARS},
    "Run2": RUN2_ERAS,
    "Run3": RUN3_ERAS,
    "full": YEARS,
    "Run2+3": YEARS,
}
BKG_PROCESSES: Tuple[str, ...] = ("QCD", "tt", "ST", "DY", "Others")


@dataclass(frozen=True)
class VariableSpec:
    key: str
    hist_name: str
    x_title: str
    xmin: float
    xmax: float
    bin_width: float
    divide_by_bin_width: bool


VARIABLE_SPECS: Dict[str, VariableSpec] = {
    "dimuon_mass": VariableSpec("dimuon_mass", "Dilepton_Mass", "m_{#mu^{+}#mu^{-}} [GeV]", 5.0, 120.0, 1.0, True),
    "jet0_pt": VariableSpec("jet0_pt", "Jet_0_Pt", "p_{T}(j_{#mu#mu}) [GeV]", 30.0, 500.0, 10.0, True),
    "jet0_eta": VariableSpec("jet0_eta", "Jet_0_Eta", "#eta(j_{#mu#mu})", -2.4, 2.4, 0.1, False),
    "jet0_phi": VariableSpec("jet0_phi", "Jet_0_Phi", "#phi(j_{#mu#mu})", -3.0, 3.0, 0.2, False),
    "jet1_pt": VariableSpec("jet1_pt", "Jet_1_Pt", "p_{T}(j_{b-tag}) [GeV]", 30.0, 500.0, 10.0, True),
    "jet1_eta": VariableSpec("jet1_eta", "Jet_1_Eta", "#eta(j_{b-tag})", -2.4, 2.4, 0.1, False),
    "jet1_phi": VariableSpec("jet1_phi", "Jet_1_Phi", "#phi(j_{b-tag})", -3.0, 3.0, 0.2, False),
    "mu_lead_pt": VariableSpec("mu_lead_pt", "Lepton_0_Pt", "p_{T}(#mu_{lead}) [GeV]", 50.0, 500.0, 20.0, True),
    "mu_lead_eta": VariableSpec("mu_lead_eta", "Lepton_0_Eta", "#eta(#mu_{lead})", -2.4, 2.4, 0.1, False),
    "mu_lead_phi": VariableSpec("mu_lead_phi", "Lepton_0_Phi", "#phi(#mu_{lead})", -3.2, 3.2, 0.2, False),
    "mu_sub_pt": VariableSpec("mu_sub_pt", "Lepton_1_Pt", "p_{T}(#mu_{sub}) [GeV]", 10.0, 200.0, 10.0, True),
    "mu_sub_eta": VariableSpec("mu_sub_eta", "Lepton_1_Eta", "#eta(#mu_{sub})", -2.4, 2.4, 0.1, False),
    "mu_sub_phi": VariableSpec("mu_sub_phi", "Lepton_1_Phi", "#phi(#mu_{sub})", -3.2, 3.2, 0.2, False),
}

VARIABLE_ALIASES: Dict[str, str] = {
    "mass": "dimuon_mass", "mumu_mass": "dimuon_mass",
    "lepton0_pt": "mu_lead_pt", "lepton0_eta": "mu_lead_eta", "lepton0_phi": "mu_lead_phi",
    "lepton1_pt": "mu_sub_pt", "lepton1_eta": "mu_sub_eta", "lepton1_phi": "mu_sub_phi",
}

# Stack draw order is bottom -> top in the manual stack.
B_TAG_STACK_DRAW_ORDER: Tuple[str, ...] = ("Others", "ST", "tt", "QCD", "DY")
LIGHT_JET_STACK_DRAW_ORDER: Tuple[str, ...] = ("Others", "ST", "tt", "QCD", "DY")

B_TAG_LEGEND_BKG_ORDER: Tuple[str, ...] = ("DY", "QCD", "tt", "ST", "Others")
LIGHT_JET_LEGEND_BKG_ORDER: Tuple[str, ...] = ("DY", "QCD", "tt", "ST", "Others")

EXP_SYST: Dict[str, Tuple[str, str]] = {
    "jer": ("JetResDown", "JetResUp"),
    "jes": ("JetEnDown", "JetEnUp"),
    "pu": ("PUDown", "PUUp"),
    "mu_trig_sf": ("MuonTriggerSFDown", "MuonTriggerSFUp"),
    "mu_id_sf": ("MuonIDSFDown", "MuonIDSFUp"),
    "mu_scale": ("MuonEnDown", "MuonEnUp"),
}

BTAG_CORR_SYST: Dict[str, Tuple[str, str]] = {
    "btag_hf_corr": ("BTagHFCorrDown", "BTagHFCorrUp"),
    "btag_lf_corr": ("BTagLFCorrDown", "BTagLFCorrUp"),
}

BTAG_UNCORR_SYST: Dict[str, Tuple[str, str]] = {
    "btag_hf_uncorr": ("BTagHFUncorrDown", "BTagHFUncorrUp"),
    "btag_lf_uncorr": ("BTagLFUncorrDown", "BTagLFUncorrUp"),
}

L1_PREFIRE_SYST: Tuple[str, str] = ("L1PrefireDown", "L1PrefireUp")

QCD_SYST: Dict[str, Tuple[str, str]] = {
    "QCD_norm": ("NormDown", "NormUp"),
    "QCD_shape": ("ShapeDown", "ShapeUp"),
}

# Primitive NF metadata written by dy_bkg_estimation.py.  In NF mode the
# nominal DY histogram bin errors contain only LightJetStat.  NFStat and the
# aMC@NLO-vs-MG modelling uncertainty are read from these scalar objects.
DY_AUX_NF_AMC_PATH = "DYAux/NF_aMC"
DY_AUX_NF_MG_PATH = "DYAux/NF_MG"
DY_AUX_NF_MODEL_PATH = "DYAux/NFModelRel"

# Final generator-theory model used by limit_workflow.py.
THEORY_PROCESSES: Tuple[str, ...] = ("tt", "ST")
PDF_ERROR_PREFIX = "PDFError"
PDF_ERROR_COUNT = 100
ALPHAS_PREFIX = "PDFAlphaS"
ALPHAS_PAIR: Tuple[int, int] = (0, 1)

# SKFlat/SKNano PDFScale convention:
#   0=(1,1), 1=(1,2), 2=(1,0.5), 3=(2,1), 4=(2,2),
#   5=(2,0.5), 6=(0.5,1), 7=(0.5,2), 8=(0.5,0.5).
# The final model keeps muF and muR as separate process-specific nuisances.
SCALE_PREFIX = "PDFScale"
SCALE_COUNT = 9
SCALE_PAIRS: Dict[str, Tuple[int, int]] = {
    "muF": (2, 1),
    "muR": (6, 3),
}

TT_MASS_FACTORS: Dict[str, Tuple[float, float]] = {
    "Run2": (0.973018, 1.027821),
    "Run3": (0.973365, 1.027501),
}

# Identical coefficients to higgs_combine/NIsoMuon/limit_workflow.py.
# Each component is coherent across its listed years and MC processes.
LUMI_NUISANCES: Dict[str, Dict[str, float]] = {
    "lumi_13TeV_1516_l": {"2016": 1.0118},
    "lumi_13TeV_151617_l": {"2016": 1.0004, "2017": 1.0055},
    "lumi_13TeV_15161718_l": {"2016": 1.0035, "2017": 1.0061, "2018": 1.0084},
    "lumi_1": {"2022": 1.0138, "2023": 1.0017},
    "lumi_2": {"2023": 1.0127},
}


@dataclass
class Config:
    base_dir: str = "/data6/Users/joonblee/SKOutput/Run2UL_v3_Run3_v13/NIsoMuon"
    era: str = "Run2"
    trigger: str = ""
    data_period: Optional[str] = None
    period_lumi_fb: Optional[float] = None
    mc_lumi_fb: Optional[float] = None

    variable: str = "dimuon_mass"

    # Region definition.  Defaults intentionally use b-jet mode.
    muon_id: str = "POGMedium"
    jet_id: str = "tight"
    jet_mode: str = "bjet"  # bjet or lightjet
    dilepton_sign: str = "OS"  # OS or SS

    # Data display mode.
    blind: bool = False
    blind_point_mode: str = "data"  # data, asimov, toy
    toy_seed: int = 37829
    blind_low: float = 11.
    blind_high: float = 80.0
    blind_visible_data_max: float = 9.0

    draw_signal: bool = False
    signal_masses: List[float] = field(default_factory=lambda: [20.0, 50.0])
    signal_scale: float = 1.0
    signal_reference_xsec_pb: float = 1.0
    signal_xsec_pb: float = -1.0

    normalisations: List[str] = field(default_factory=lambda: ["events"])

    xmin: Optional[float] = None
    xmax: Optional[float] = None
    bin_width: Optional[float] = None
    rebin_factor: int = 1
    bin_edges: List[float] = field(default_factory=list)

    qcd_method: str = "data-driven"  # data-driven or mc
    qcd_normalise: bool = True         # single (Data - non-QCD MC) / QCD MC factor
    qcd_normalisation_diagnostics: bool = False
    dy_method: str = "data-driven"   # mc or data-driven
    dy_shape_model: str = "none"
    dy_norm_prior: float = 1.5
    uncertainty: str = "stat-only"   # stat-only or syst+stat
    draw_systematics: bool = False

    qcd_data_driven_file: str = "NIsoMuon_SS_fit.root"
    qcd_mc_file: str = "NIsoMuon_QCD_Inclusive.root"
    dy_data_driven_file: str = "NIsoMuon_DYJets_est.root"
    dy_mc_file: str = "NIsoMuon_DYJets_Inclusive.root"
    tt_file: str = "NIsoMuon_tt.root"
    tt_norm: float = 1.0
    top_pt_reweight: bool = False
    tt_on_top: bool = False  # Used by the dedicated comparison renderer.
    st_file: str = "NIsoMuon_ST.root"
    others_file: str = "NIsoMuon_Others.root"

    divide_by_bin_width: bool = True

    output_dir: str = "plots"
    extensions: List[str] = field(default_factory=lambda: ["pdf", "png"])
    save_root: bool = False

    logy: bool = True
    draw_ratio: bool = True
    ratio_min: float = 0.5
    ratio_max: float = 1.5
    ymin: Optional[float] = 10.0
    ymax: Optional[float] = None
    cms_label: str = "Preliminary"

    left_margin: float = 0.120
    right_margin: float = 0.050
    main_top_margin: float = 0.100
    main_bottom_margin: float = 0.030
    no_ratio_bottom_margin: float = 0.130
    ratio_top_margin: float = 0.040
    ratio_bottom_margin: float = 0.350
    y_axis_title_ndc_x: float = 0.04
    main_y_axis_title_size: float = 0.045
    ratio_y_axis_title_size: float = 0.11

    strict: bool = False
    verbose_warnings: bool = True
    verbose_systematics: bool = True


@dataclass
class Uncertainty:
    low: List[float] = field(default_factory=list)
    high: List[float] = field(default_factory=list)


@dataclass
class PlotInputs:
    years: List[str]
    lumi_pb: float
    bkg: Dict[str, object] = field(default_factory=dict)
    bkg_by_year: Dict[str, Dict[str, object]] = field(default_factory=dict)
    bkg_total: Optional[object] = None
    data: Optional[object] = None
    qcd_normalisation_factor: float = 1.0
    qcd_transfers: Dict[str, dict] = field(default_factory=dict)
    signals: List[Tuple[float, object]] = field(default_factory=list)
    stat: Uncertainty = field(default_factory=Uncertainty)
    syst: Uncertainty = field(default_factory=Uncertainty)
    total: Uncertainty = field(default_factory=Uncertainty)
    warnings: List[str] = field(default_factory=list)


class NameFactory:
    def __init__(self) -> None:
        self.counter = 0

    def unique(self, prefix: str) -> str:
        self.counter += 1
        clean = str(prefix).replace("/", "_").replace(" ", "_").replace(".", "p")
        clean = re.sub(r"[^A-Za-z0-9_]+", "_", clean)
        return f"{clean}_{self.counter}"


_NAMES = NameFactory()


def import_root():
    try:
        import ROOT  # type: ignore
    except Exception as exc:  # pragma: no cover - ROOT is normally unavailable outside CMSSW/ROOT env.
        raise RuntimeError(
            "Could not import PyROOT. Run inside a ROOT/CMSSW environment, e.g. cmsenv, "
            f"or install ROOT with Python bindings. Original error: {exc}"
        )
    ROOT.gROOT.SetBatch(True)
    try:
        ROOT.TH1.AddDirectory(False)
    except Exception:
        pass
    return ROOT


def normalise_key(value: str) -> str:
    return value.lower().replace("_", "").replace("-", "").replace("+", "").replace(" ", "")


def canonical_background_method(value: str, *, option_name: str) -> str:
    key = normalise_key(value)
    if key in {"mc", "mconly", "simulation", "sim", "fullymc"}:
        return "mc"
    if key in {"", "data", "datadriven", "dd", "fit", "final", "datafit"}:
        return "data-driven"
    raise ValueError(f"Unknown {option_name}: {value}. Use 'mc' or 'data-driven'.")


def canonical_uncertainty(value: str) -> Tuple[str, bool]:
    key = normalise_key(value)
    if key in {"stat", "statonly", "statistical", "nosyst", "nosystematics"}:
        return "stat-only", False
    if key in {"syststat", "statandsyst", "systandstat", "full", "syst", "systematic", "systematics"}:
        return "syst+stat", True
    raise ValueError(f"Unknown uncertainty mode: {value}. Use 'stat-only' or 'syst+stat'.")


def canonical_jet_mode(value: str) -> str:
    key = normalise_key(value)
    if key in {"b", "bjet", "btag", "btagged"}:
        return "bjet"
    if key in {"light", "lightjet", "lj", "veto", "vetobjet"}:
        return "lightjet"
    raise ValueError(f"Unknown jet mode: {value}. Use 'bjet' or 'lightjet'.")


def canonical_dilepton_sign(value: str) -> str:
    key = normalise_key(value)
    if key in {"os", "oppositesign", "opposite", "opp", "oppositecharge"}:
        return "OS"
    if key in {"ss", "samesign", "same", "samecharge"}:
        return "SS"
    raise ValueError(f"Unknown dilepton sign: {value}. Use 'OS'/'opposite-sign' or 'SS'/'same-sign'.")


def canonical_data_mode(value: str) -> Tuple[bool, str, str]:
    key = normalise_key(value)
    if key in {"unblind", "observed", "datafull", "fulldata"}:
        return False, "data", "unblind"
    if key in {"blind", "blinddata", "blindlowmass", "lowmass", "lowmassdata", "data"}:
        return True, "data", "blind"
    if key in {"asimov", "blindasimov", "unblindasimov", "expected"}:
        return True, "asimov", "asimov"
    if key in {"toy", "blindtoy", "unblindtoy", "pseudodata", "pseudo"}:
        return True, "toy", "toy"
    raise ValueError(
        f"Unknown data mode: {value}. Use blind, blind_asimov, blind_toy, or unblind."
    )


def parse_float_list(value: str) -> List[float]:
    tokens = re.split(r"[,;:\s]+", value.strip())
    out: List[float] = []
    for token in tokens:
        if not token:
            continue
        cleaned = token.replace("GeV", "").replace("gev", "").replace("M-", "").replace("p", ".")
        out.append(float(cleaned))
    if not out:
        raise argparse.ArgumentTypeError("At least one value is required.")
    return out


def parse_str_list(value: str) -> List[str]:
    tokens = [x.strip() for x in re.split(r"[,;:\s]+", value.strip()) if x.strip()]
    if not tokens:
        raise argparse.ArgumentTypeError("At least one value is required.")
    return tokens


def parse_optional_float(value: str) -> Optional[float]:
    key = value.strip().lower()
    if key in {"auto", "none", "-1"}:
        return None
    return float(value)


def mass_label(mass: float) -> str:
    if abs(mass - round(mass)) < 1.0e-9:
        return str(int(round(mass)))
    return f"{mass:.8g}".replace(".", "p")


def base_region(cfg: Config) -> str:
    tag = "BJet" if cfg.jet_mode == "bjet" else "LightJet"
    sign = canonical_dilepton_sign(cfg.dilepton_sign)
    return f"{sign}_{cfg.muon_id}_{cfg.jet_id}_{tag}_NIsoDimuon"


def canonical_variable(value: str) -> str:
    key = value.strip().lower().replace("-", "_")
    key = VARIABLE_ALIASES.get(key, key)
    if key == "all":
        return key
    if key not in VARIABLE_SPECS:
        raise ValueError(
            f"Unknown variable: {value}. Use one of: "
            + ", ".join(["all"] + list(VARIABLE_SPECS))
        )
    return key


def variable_spec(cfg: Config) -> VariableSpec:
    return VARIABLE_SPECS[canonical_variable(cfg.variable)]


def hist_path(cfg: Config, region: str) -> str:
    spec = variable_spec(cfg)
    return f"{region}/{spec.hist_name}___{region}"


def syst_region(cfg: Config, suffix: str) -> str:
    region = base_region(cfg).replace("_NIsoDimuon", "")
    return f"{region}_Syst_{suffix}_NIsoDimuon"


def stack_draw_order(cfg: Config) -> Tuple[str, ...]:
    if cfg.tt_on_top:
        return ("Others", "ST", "QCD", "DY", "tt")
    return LIGHT_JET_STACK_DRAW_ORDER if cfg.jet_mode == "lightjet" else B_TAG_STACK_DRAW_ORDER


def legend_bkg_order(cfg: Config) -> Tuple[str, ...]:
    if cfg.tt_on_top:
        return tuple(reversed(stack_draw_order(cfg)))
    return LIGHT_JET_LEGEND_BKG_ORDER if cfg.jet_mode == "lightjet" else B_TAG_LEGEND_BKG_ORDER


def is_mass_variable(cfg: Config) -> bool:
    return canonical_variable(cfg.variable) == "dimuon_mass"


def use_qcd_mc(cfg: Config) -> bool:
    # The fitted SS QCD template is a dimuon-mass estimator.  Object-level
    # validation plots therefore compare data with the full MC stack.
    return (not is_mass_variable(cfg)) or cfg.qcd_method == "mc"


def use_dy_mc(cfg: Config) -> bool:
    # The data-driven DY estimator is defined for the dimuon-mass template.
    # Use DY MC for pT/eta/phi validation distributions.
    return (not is_mass_variable(cfg)) or cfg.dy_method == "mc"


def root_file_by_process(cfg: Config) -> Dict[str, str]:
    return {
        "QCD": cfg.qcd_mc_file if use_qcd_mc(cfg) else cfg.qcd_data_driven_file,
        "tt": cfg.tt_file,
        "ST": cfg.st_file,
        "DY": cfg.dy_mc_file if use_dy_mc(cfg) else cfg.dy_data_driven_file,
        "Others": cfg.others_file,
    }


def process_label(cfg: Config) -> Dict[str, str]:
    return {
        "QCD": "QCD" if use_qcd_mc(cfg) else "QCD (SS data)",
        "tt": "t#bar{t}",
        "ST": "single top",
        "DY": "DY" if use_dy_mc(cfg) else "DY (light-jet data)",
        "Others": "Others",
    }


def process_fill_color(ROOT) -> Dict[str, int]:
    return {
        "QCD": ROOT.kAzure - 9,
        "tt": ROOT.kOrange - 2,
        "ST": ROOT.kViolet - 4,
        "DY": ROOT.kGray + 1,
        "Others": ROOT.kSpring - 9,
    }


def signal_colors(ROOT) -> List[int]:
    return [ROOT.kRed + 1, ROOT.kGreen + 2, ROOT.kBlue + 1, ROOT.kViolet + 1, ROOT.kMagenta + 2, ROOT.kCyan + 2]


def lumi_rel_syst(year: str) -> float:
    if year in {"2016preVFP", "2016postVFP"}:
        return 0.012
    if year == "2017":
        return 0.023
    if year == "2018":
        return 0.025
    if year in {"2022", "2022EE"}:
        return 0.014
    if year in {"2023", "2023BPix"}:
        return 0.013
    return 0.0


def lumi_group(year: str) -> str:
    if year.startswith("2016"):
        return "2016"
    if year in {"2022", "2022EE"}:
        return "2022"
    if year in {"2023", "2023BPix"}:
        return "2023"
    return year


def lumi_fb(year: str) -> float:
    values = {
        "2016preVFP": 19.52,
        "2016postVFP": 16.81,
        "2017": 41.48,
        "2018": 59.83,
        "2022": 7.9804,
        "2022EE": 26.6717,
        "2023": 18.064,
        "2023BPix": 9.693,
    }
    return values.get(year, 0.0)


def canonical_era(era_in: str) -> str:
    key = era_in.lower()
    aliases = {
        "run2": "Run2",
        "run3": "Run3",
        "full": "full",
        "run2+3": "Run2+3",
        "run23": "Run2+3",
    }
    return aliases.get(key, era_in)


def years_for_era(era_in: str) -> List[str]:
    era = canonical_era(era_in)
    if era in ERA_GROUPS:
        return list(ERA_GROUPS[era])
    raise ValueError(
        f"Unknown era/year: {era_in}. Use one of: " + ", ".join(ERA_GROUPS)
    )


def lumi_pb_for_years(years: Sequence[str]) -> float:
    return sum(lumi_fb(year) * 1000.0 for year in years)


def validate_data_period(cfg: Config) -> None:
    """Validate the diagnostic selection before opening ROOT or data files."""
    if not cfg.data_period:
        if cfg.period_lumi_fb is not None or cfg.mc_lumi_fb is not None:
            raise ValueError("Luminosity overrides require --data-period.")
        return
    if cfg.era != "2016postVFP" or cfg.data_period not in POSTVFP_DATA_LUMI_FB:
        raise ValueError("--data-period F/G/H requires --era 2016postVFP.")
    lumi = selected_period_lumi_fb(cfg)
    mc_lumi = POSTVFP_MC_LUMI_FB if cfg.mc_lumi_fb is None else cfg.mc_lumi_fb
    if not (math.isfinite(lumi) and math.isfinite(mc_lumi) and 0 < lumi <= mc_lumi):
        raise ValueError("Period/MC luminosities must be finite and 0 < period <= MC.")
    if cfg.qcd_normalisation_diagnostics:
        raise ValueError("--qcd-normalisation-diagnostics audits full-era producer inputs; "
                         "run it without --data-period.")


def selected_period_lumi_fb(cfg: Config) -> float:
    return (POSTVFP_DATA_LUMI_FB[cfg.data_period] if cfg.period_lumi_fb is None
            else cfg.period_lumi_fb)


def period_prediction_scale(cfg: Config, year: str) -> float:
    if not cfg.data_period:
        return 1.0
    if year != "2016postVFP":
        raise ValueError("Period prediction scaling is only defined for 2016postVFP.")
    return selected_period_lumi_fb(cfg) / (POSTVFP_MC_LUMI_FB if cfg.mc_lumi_fb is None else cfg.mc_lumi_fb)


def plot_era_tag(cfg: Config) -> str:
    return f"{cfg.era}_SingleMuon_{cfg.data_period}" if cfg.data_period else cfg.era


def lumi_label(era: str, lumi_pb: float) -> str:
    canonical = canonical_era(era)
    if canonical in {"full", "Run2+3"}:
        return (
            f"{RUN2_LUMI_LABEL_FB} fb^{{-1}} (13 TeV) + "
            f"{RUN3_LUMI_LABEL_FB} fb^{{-1}} (13.6 TeV)"
        )
    if canonical == "Run2":
        return f"{RUN2_LUMI_LABEL_FB} fb^{{-1}} (13 TeV)"
    if canonical == "Run3":
        return f"{RUN3_LUMI_LABEL_FB} fb^{{-1}} (13.6 TeV)"
    energy = "13.6 TeV" if canonical in RUN3_ERAS else "13 TeV"
    return f"{lumi_pb / 1000.0:.1f} fb^{{-1}} ({energy})"


def root_dir_for_year(cfg: Config, year: str, collection: str = "") -> str:
    parts = [cfg.base_dir]
    if collection:
        parts.append(collection)
    parts.append(year)
    if cfg.trigger:
        parts.append(cfg.trigger)
    return os.path.join(*parts)


def exists(path: str) -> bool:
    return os.path.exists(path)


def add_warning(cfg: Config, warnings: List[str], msg: str) -> None:
    if cfg.strict:
        raise RuntimeError(msg)
    warnings.append(msg)


def parse_mass_from_signal_file(path: str) -> Optional[float]:
    base = os.path.basename(path)
    match = re.match(r"NIsoMuon_Zp_M-([^./]+(?:p[0-9]+)?(?:\.[0-9]+)?)\.root$", base)
    if not match:
        return None
    try:
        return float(match.group(1).replace("p", "."))
    except ValueError:
        return None


def locate_signal_file(root_dir: str, mass: float) -> str:
    """Locate a nominal signal file without applying warning or strict policy."""
    label = mass_label(mass)
    candidates = [
        os.path.join(root_dir, f"NIsoMuon_Zp_M-{label}.root"),
        os.path.join(root_dir, f"NIsoMuon_Zp_M-{mass:.0f}.root"),
        os.path.join(root_dir, f"NIsoMuon_Zp_M-{mass:.1f}.root"),
    ]
    for path in candidates:
        if exists(path):
            return path

    pattern = os.path.join(root_dir, "NIsoMuon_Zp_M-*.root")
    for path in sorted(glob.glob(pattern)):
        parsed = parse_mass_from_signal_file(path)
        if parsed is not None and abs(parsed - mass) < 1.0e-6:
            return path
    return ""


def find_signal_file(
    cfg: Config,
    root_dir: str,
    mass: float,
    warnings: List[str],
    *,
    report_missing: bool = True,
) -> str:
    path = locate_signal_file(root_dir, mass)
    if path:
        return path
    if report_missing:
        add_warning(cfg, warnings, f"Missing signal file for M-{mass_label(mass)} under {root_dir}")
    return ""


def process_file(
    cfg: Config,
    year: str,
    process: str,
    signal_mass: float,
    syst_suffix: str,
    warnings: List[str],
    *,
    syst_subdir: str = "RunSyst",
    report_missing: bool = True,
) -> str:
    nominal_dir = root_dir_for_year(cfg, year)
    is_syst = bool(syst_suffix)
    selected_dir = root_dir_for_year(cfg, year, syst_subdir) if is_syst else nominal_dir
    if process == "tt" and cfg.top_pt_reweight:
        study_cfg = replace(cfg, base_dir=os.path.join(cfg.base_dir, "TopPtReweight"))
        selected_dir = root_dir_for_year(study_cfg, year, syst_subdir if is_syst else "")

    if process == "data":
        if is_syst:
            return ""
        name = f"Skim_NIsoMuon_SingleMuon_{cfg.data_period}.root" if cfg.data_period else "data.root"
        return os.path.join(nominal_dir, name)

    if process == "sig":
        sig = find_signal_file(
            cfg, nominal_dir, signal_mass, warnings, report_missing=report_missing
        )
        if not sig:
            return ""
        return os.path.join(selected_dir, os.path.basename(sig)) if is_syst else sig

    files = root_file_by_process(cfg)
    if process not in files:
        if report_missing:
            add_warning(cfg, warnings, f"Unknown process: {process}")
        return ""

    return os.path.join(selected_dir, files[process])


def read_hist(ROOT, filename: str, path: str):
    """Read and detach one histogram, returning (histogram, error message)."""
    if not filename:
        return None, "empty ROOT filename"
    if not exists(filename):
        return None, f"missing ROOT file {filename}"

    f = ROOT.TFile.Open(filename, "READ")
    if not f or f.IsZombie():
        if f:
            f.Close()
        return None, f"could not open ROOT file {filename}"

    h = f.Get(path)
    if not h:
        f.Close()
        return None, f"missing histogram {filename}:{path}"

    out = h.Clone(_NAMES.unique(h.GetName()))
    out.SetDirectory(0)
    f.Close()
    return out, None


def open_hist(
    ROOT,
    cfg: Config,
    filename: str,
    path: str,
    warnings: List[str],
    *,
    report_missing: bool = True,
):
    h, error = read_hist(ROOT, filename, path)
    if error:
        if report_missing:
            add_warning(cfg, warnings, error)
        return None
    return h


def load_year_hist(
    ROOT,
    cfg: Config,
    year: str,
    process: str,
    signal_mass: float,
    warnings: List[str],
    syst_suffix: str = "",
    *,
    syst_subdir: str = "RunSyst",
    report_missing: bool = True,
):
    filename = process_file(
        cfg,
        year,
        process,
        signal_mass,
        syst_suffix,
        warnings,
        syst_subdir=syst_subdir,
        report_missing=report_missing,
    )
    if not filename:
        return None
    region = syst_region(cfg, syst_suffix) if syst_suffix else base_region(cfg)
    h = open_hist(
        ROOT,
        cfg,
        filename,
        hist_path(cfg, region),
        warnings,
        report_missing=report_missing,
    )
    if h and process != "data":
        apply_scale(h, period_prediction_scale(cfg, year))
    if not h and process == "tt" and cfg.top_pt_reweight and not syst_suffix:
        raise RuntimeError(f"Missing TopPtReweight ttbar histogram: {filename}:{hist_path(cfg, region)}")
    # A missing period data file must not fall back to merged data or Asimov.
    if not h and process == "data" and cfg.data_period:
        raise RuntimeError(f"Missing period data histogram: {filename}:{hist_path(cfg, region)}")
    return h

def sum_hists(hists: Iterable[object], name_prefix: str):
    out = None
    for h in hists:
        if not h:
            continue
        if out is None:
            out = h.Clone(_NAMES.unique(name_prefix))
            out.SetDirectory(0)
        else:
            out.Add(h)
    return out


def sum_background_hists(bkg: Dict[str, object], name_prefix: str):
    return sum_hists([bkg.get(proc) for proc in BKG_PROCESSES], name_prefix)


def combined_hist(
    ROOT,
    cfg: Config,
    years: Sequence[str],
    process: str,
    signal_mass: float,
    warnings: List[str],
    syst_suffix: str = "",
    *,
    syst_subdir: str = "RunSyst",
    report_missing: bool = True,
):
    parts = []
    for year in years:
        h = load_year_hist(
            ROOT,
            cfg,
            year,
            process,
            signal_mass,
            warnings,
            syst_suffix=syst_suffix,
            syst_subdir=syst_subdir,
            report_missing=report_missing,
        )
        if h:
            parts.append(h)
    return sum_hists(parts, f"{process}_combined")


# Opt-in mass binning for the two comparison scripts; plotter.py defaults stay unchanged.
COMPARISON_MASS_EDGES = (
    5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20,
    22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 45, 50, 55, 60, 70, 80,
)


def apply_comparison_mass_binning(cfg: Config) -> Config:
    """Use variable mass edges unless explicit edges, width or a different range is supplied."""
    if (is_mass_variable(cfg) and not cfg.bin_edges and cfg.bin_width is None
            and cfg.xmin in (None, 5.0) and cfg.xmax in (None, 80.0)):
        return replace(cfg, bin_edges=list(COMPARISON_MASS_EDGES))
    return cfg


def make_bin_edges(cfg: Config) -> List[float]:
    """Build final plotting edges using variable-specific defaults."""
    if cfg.rebin_factor < 1:
        raise ValueError("rebin_factor must be a positive integer.")

    spec = variable_spec(cfg)
    if cfg.bin_edges:
        if len(cfg.bin_edges) < 2:
            raise ValueError("At least two bin edges are required.")
        for left, right in zip(cfg.bin_edges, cfg.bin_edges[1:]):
            if left >= right:
                raise ValueError("Bin edges must be increasing.")
        base_edges = [float(x) for x in cfg.bin_edges]
    else:
        xmin = spec.xmin if cfg.xmin is None else float(cfg.xmin)
        xmax = spec.xmax if cfg.xmax is None else float(cfg.xmax)
        width = spec.bin_width if cfg.bin_width is None else float(cfg.bin_width)
        if width <= 0.0:
            raise ValueError("bin_width must be positive.")
        if xmax <= xmin:
            raise ValueError("xmax must be larger than xmin.")
        base_edges = []
        x = xmin
        while x < xmax - 1.0e-9:
            base_edges.append(float(x))
            x += width
        base_edges.append(float(xmax))

    if cfg.rebin_factor == 1:
        return base_edges
    n_base_bins = len(base_edges) - 1
    rebinned_edges = [base_edges[0]]
    idx = cfg.rebin_factor
    while idx < n_base_bins:
        rebinned_edges.append(base_edges[idx])
        idx += cfg.rebin_factor
    if rebinned_edges[-1] != base_edges[-1]:
        rebinned_edges.append(base_edges[-1])
    return rebinned_edges


def rebin_hist(h, edges: Sequence[float]):
    if not h:
        return None
    nbins = len(edges) - 1
    arr = array("d", [float(x) for x in edges])
    out = h.Rebin(nbins, _NAMES.unique(f"{h.GetName()}_rebin"), arr)
    out.SetDirectory(0)
    return out


def apply_scale(h, scale: float) -> None:
    if h and abs(scale - 1.0) > 0.0:
        h.Scale(scale)


def apply_bin_width_normalization(cfg: Config, h) -> None:
    if not h or not cfg.divide_by_bin_width or not variable_spec(cfg).divide_by_bin_width:
        return
    for ib in range(1, h.GetNbinsX() + 1):
        width = h.GetXaxis().GetBinWidth(ib)
        if width <= 0.0:
            continue
        h.SetBinContent(ib, h.GetBinContent(ib) / width)
        h.SetBinError(ib, h.GetBinError(ib) / width)


def plot_scale(cfg: Config, norm: str, lumi_pb: float) -> float:
    if norm == "events":
        return 1.0
    if norm == "xsec":
        if canonical_era(cfg.era) in {"full", "Run2+3"}:
            raise ValueError(
                "Run2+Run3 combines 13 and 13.6 TeV data. Use event yields, "
                "not one cross-section normalisation, for --era full/Run2+3."
            )
        return 1.0 / lumi_pb
    raise ValueError(f"Unknown normalisation: {norm}")


def signal_scale(cfg: Config) -> float:
    scale = cfg.signal_scale
    if cfg.signal_xsec_pb >= 0.0:
        scale *= cfg.signal_xsec_pb / cfg.signal_reference_xsec_pb
    return scale


def signal_scale_label(cfg: Config) -> str:
    if cfg.signal_xsec_pb >= 0.0:
        return f"#sigma={cfg.signal_xsec_pb:g} pb, #times {cfg.signal_scale:g}"
    if abs(cfg.signal_scale - 1.0) > 1.0e-12:
        return f"#alpha_{{qZ'}} = {cfg.signal_scale:g}"
    return ""


def y_axis_title(cfg: Config, norm: str) -> str:
    per_width = cfg.divide_by_bin_width and variable_spec(cfg).divide_by_bin_width
    if norm == "events":
        return "Events / GeV" if per_width else "Events / bin"
    if norm == "xsec":
        return "d#sigma/dx [pb/GeV]" if per_width else "#sigma [pb] / bin"
    return ""


def zero_uncertainty(nbins: int) -> Uncertainty:
    return Uncertainty(low=[0.0] * nbins, high=[0.0] * nbins)



def qcd_mc_uses_low_mass_anchor(cfg: Config) -> bool:
    return (use_qcd_mc(cfg) and cfg.qcd_normalise and cfg.blind
            and cfg.blind_point_mode == "data" and is_mass_variable(cfg))


def _hist_integral_for_qcd_normalisation(cfg: Config, h) -> float:
    """Return an integral proportional to event yield over the plotted bins.

    Histograms may already have been divided by bin width and/or luminosity.
    The luminosity factor cancels in the QCD normalisation ratio.  If a
    histogram has been divided by bin width, multiply each bin back by its
    width before summing so variable-width plotting does not bias the factor.
    """
    if not h:
        return 0.0

    total = 0.0
    per_width = cfg.divide_by_bin_width and variable_spec(cfg).divide_by_bin_width
    low_mass_anchor = qcd_mc_uses_low_mass_anchor(cfg)
    low, high = QCD_TRANSFER_LOW_WINDOW
    high = min(high, cfg.blind_visible_data_max, cfg.blind_low)
    if low_mass_anchor:
        if high <= low:
            raise ValueError("No open low-mass QCD-MC normalisation window.")
        effective = whole_bin_window(h, low, high)
        if not all(math.isclose(a, b, rel_tol=0, abs_tol=1e-8)
                   for a, b in zip(effective, (low, high))):
            raise ValueError("QCD-MC normalisation requires native bins covering the low-mass window.")

    for ib in range(1, h.GetNbinsX() + 1):
        if low_mass_anchor:
            high_edge = h.GetXaxis().GetBinUpEdge(ib)
            low_edge = h.GetXaxis().GetBinLowEdge(ib)
            if low_edge < low - 1e-9 or high_edge > high + 1e-9:
                continue

        value = float(h.GetBinContent(ib))
        if per_width:
            value *= float(h.GetXaxis().GetBinWidth(ib))
        total += value

    return total


def qcd_normalisation_factor(
    cfg: Config,
    data,
    bkg: Dict[str, object],
    warnings: List[str],
) -> float:
    """Compute one QCD MC scale factor: (Data - selected non-QCD) / QCD MC."""
    if not cfg.qcd_normalise:
        return 1.0

    # Do not derive a QCD normalisation factor from observed data when the
    # displayed points are blinded background-only pseudo-data.  In Asimov/toy
    # modes the MC prediction therefore keeps its nominal QCD normalisation.
    if cfg.blind and cfg.blind_point_mode in {"asimov", "toy"}:
        print(
            "[INFO] QCD normalisation from data is disabled in "
            f"{cfg.blind_point_mode} mode; using QCD factor 1."
        )
        return 1.0

    if not use_qcd_mc(cfg):
        # The SS data-driven QCD template already has its own normalisation.
        return 1.0

    qcd = bkg.get("QCD")
    if not data or not qcd:
        add_warning(
            cfg,
            warnings,
            "QCD normalisation requested but data or QCD MC histogram is missing; using factor 1.",
        )
        return 1.0

    n_data = _hist_integral_for_qcd_normalisation(cfg, data)
    n_qcd = _hist_integral_for_qcd_normalisation(cfg, qcd)
    n_nonqcd = 0.0
    for proc in BKG_PROCESSES:
        if proc == "QCD":
            continue
        n_nonqcd += _hist_integral_for_qcd_normalisation(cfg, bkg.get(proc))

    if n_qcd <= 0.0:
        add_warning(
            cfg,
            warnings,
            f"QCD normalisation denominator is non-positive ({n_qcd:g}); using factor 1.",
        )
        return 1.0

    numerator = n_data - n_nonqcd
    if numerator < 0.0:
        add_warning(
            cfg,
            warnings,
            "QCD normalisation gives Data - non-QCD MC < 0. "
            "Using a non-negative QCD factor of 0.",
        )

    factor = max(0.0, numerator / n_qcd)
    print(
        "[INFO] QCD normalisation: "
        f"(Data - non-QCD) / QCD MC = {factor:.6g} "
        f"(Data={n_data:.6g}, non-QCD={n_nonqcd:.6g}, QCD={n_qcd:.6g})"
    )
    if qcd_mc_uses_low_mass_anchor(cfg):
        print(f"[INFO] QCD-MC normalisation window: 5--{min(9.0, cfg.blind_visible_data_max, cfg.blind_low):g} GeV; native bins")
    return factor


def apply_qcd_normalisation(
    cfg: Config,
    bkg: Dict[str, object],
    bkg_by_year: Dict[str, Dict[str, object]],
    data,
    warnings: List[str],
    *,
    factor: Optional[float] = None,
) -> float:
    """Scale nominal QCD MC by one common factor for the selected era group."""
    if factor is None:
        factor = qcd_normalisation_factor(cfg, data, bkg, warnings)
    if abs(factor - 1.0) < 1.0e-15:
        return factor

    qcd = bkg.get("QCD")
    if qcd:
        qcd.Scale(factor)

    for by_proc in bkg_by_year.values():
        h = by_proc.get("QCD")
        if h:
            h.Scale(factor)

    return factor


def bkg_stat_uncertainty(cfg: Config, bkg: Dict[str, object]) -> Uncertainty:
    if not bkg:
        return Uncertainty()
    first = next(iter(bkg.values()))
    n = first.GetNbinsX()
    e2 = [0.0] * n

    for proc, h in bkg.items():
        # Correlated fitted QCD statistics are added from QCDStat/metadata below,
        # rather than its zero TH1 errors. For data-driven DY, the
        # nominal TH1 errors intentionally contain only the background-subtracted
        # light-jet data statistical component (LightJetStat), so DY remains in
        # this statistical band.  NFStat/NFModel are added separately below.
        if proc == "QCD" and not use_qcd_mc(cfg):
            continue
        for ib in range(1, n + 1):
            err = h.GetBinError(ib)
            e2[ib - 1] += err * err

    err = [math.sqrt(x) for x in e2]
    return Uncertainty(low=err[:], high=err[:])


def add_qcd_stat_uncertainty(ROOT, cfg, years, by_year, stat, scale, transfers=None):
    """Era-local bounds in quadrature; common MC transport correlated within Run."""
    if use_qcd_mc(cfg) or not is_mass_variable(cfg):
        return stat
    bin_results = [{} for _ in stat.low]
    per_width = cfg.divide_by_bin_width and variable_spec(cfg).divide_by_bin_width
    for year in years:
        nominal = by_year.get(year, {}).get("QCD")
        if not nominal:
            raise RuntimeError(f"{year}: missing QCD nominal histogram for statistical propagation.")
        filename = process_file(cfg, year, "QCD", -1.0, "", [], report_missing=False)
        f = ROOT.TFile.Open(filename, "READ")
        try:
            if not f or f.IsZombie():
                raise ValueError("Could not open QCD nominal ROOT file.")
            path = hist_path(cfg, base_region(cfg))
            inputs = read_qcd_stat_inputs(f, year, path)
            transfer = inputs[0]["transfer_statistics"]
            if transfers is not None:
                transfers[year] = transfer
            data_low, mc_low, mc_high = qcd_transfer_factors(transfer)
            windows, _ = qcd_transfer_windows(inputs)
            method = transfer.get("method", "mc-double-ratio")
            recipe = (f"R_data*D_common({transfer['common_transfer']['group']})" if method in COMMON_MC_METHODS else
                      "R_data*R_MC_high/R_MC_low" if method == "mc-double-ratio" else "R_data(low)")
            print(f"[qcd-transfer-check] {year}: {windows[0][0]:g}--{windows[0][1]:g} GeV R_data={data_low:.6g}, "
                  f"R_MC={mc_low:.6g}; {windows[1][0]:g}--{windows[1][1]:g} GeV R_MC={mc_high:.6g}, "
                  f"T_high={transfer['high_transfer']:.6g} (={recipe}); method={transfer_method_label(method)}; "
                  "no additional QCD normalisation")
            native = inputs[1]
            for ib in range(1, nominal.GetNbinsX() + 1):
                axis = nominal.GetXaxis()
                low, high = axis.GetBinLowEdge(ib), axis.GetBinUpEdge(ib)
                if high <= native.GetXaxis().GetXmin() or low >= native.GetXaxis().GetXmax():
                    continue
                low_eff, high_eff = whole_bin_window(native, low, high)
                if not (math.isclose(low_eff, low, abs_tol=1e-8) and math.isclose(high_eff, high, abs_tol=1e-8)):
                    raise ValueError("QCD plotting edges must coincide with native template bin edges.")
                factor = scale * period_prediction_scale(cfg, year)
                if per_width:
                    factor /= axis.GetBinWidth(ib)
                result = qcd_root_window_statistics(inputs, low_eff, high_eff,
                                                    float(nominal.GetBinContent(ib)) / factor)
                bin_results[ib - 1][year] = dict(result,
                    sigma_local_stat_bound=abs(factor) * result["sigma_local_stat_bound"],
                    sigma_mc_transfer_stat=abs(factor) * result["sigma_mc_transfer_stat"],
                    sigma_run_low_stat=abs(factor) * result["sigma_run_low_stat"])
        except (ValueError, KeyError, TypeError, OverflowError) as exc:
            raise RuntimeError(f"{year}: {filename}: {exc}") from exc
        finally:
            if f:
                f.Close()
    variances = [combine_qcd_stat_components(results) ** 2 for results in bin_results]
    print("[stat-check] QCD: shared transfer statistics correlated within Run; SS-fit statistics are era-local")
    return Uncertainty(low=[math.sqrt(a * a + v) for a, v in zip(stat.low, variances)],
                       high=[math.sqrt(a * a + v) for a, v in zip(stat.high, variances)])


def add_delta_pair_shift(delta_down, delta_up, down2: List[float], up2: List[float]) -> None:
    """Add one correlated up/down source represented by varied-minus-nominal shifts."""
    if not delta_down or not delta_up:
        return
    n = min(delta_down.GetNbinsX(), delta_up.GetNbinsX(), len(down2), len(up2))
    for ib in range(1, n + 1):
        dd = float(delta_down.GetBinContent(ib))
        du = float(delta_up.GetBinContent(ib))
        up = max(0.0, du, dd)
        down = max(0.0, -du, -dd)
        up2[ib - 1] += up * up
        down2[ib - 1] += down * down


def add_symmetric_hist_shift(h, rel: float, down2: List[float], up2: List[float]) -> None:
    if not h or rel <= 0.0:
        return
    for ib in range(1, h.GetNbinsX() + 1):
        delta = abs(rel * h.GetBinContent(ib))
        up2[ib - 1] += delta * delta
        down2[ib - 1] += delta * delta


def add_symmetric_delta_hist(h_delta, down2: List[float], up2: List[float]) -> None:
    """Add one already-constructed symmetric absolute shift histogram."""
    if not h_delta:
        return
    for ib in range(1, h_delta.GetNbinsX() + 1):
        delta = abs(float(h_delta.GetBinContent(ib)))
        up2[ib - 1] += delta * delta
        down2[ib - 1] += delta * delta


def add_variation_envelope_shift(
    nominal,
    variations: Sequence[object],
    down2: List[float],
    up2: List[float],
) -> None:
    if not nominal or not variations:
        return
    for ib in range(1, nominal.GetNbinsX() + 1):
        nom = float(nominal.GetBinContent(ib))
        deltas = [float(h.GetBinContent(ib)) - nom for h in variations if h]
        if not deltas:
            continue
        up = max([0.0] + deltas)
        down = max([0.0] + [-delta for delta in deltas])
        up2[ib - 1] += up * up
        down2[ib - 1] += down * down


def add_symmetric_delta_pair_shift(
    delta_down,
    delta_up,
    down2: List[float],
    up2: List[float],
) -> None:
    # Symmetric source using the largest absolute +/-1 sigma shift.
    if not delta_down or not delta_up:
        return
    n = min(delta_down.GetNbinsX(), delta_up.GetNbinsX(), len(down2), len(up2))
    for ib in range(1, n + 1):
        sigma = max(
            abs(float(delta_down.GetBinContent(ib))),
            abs(float(delta_up.GetBinContent(ib))),
        )
        down2[ib - 1] += sigma * sigma
        up2[ib - 1] += sigma * sigma


def hessian_sigma_hist(nominal, variations: Sequence[object], name_prefix: str):
    # sqrt(sum_i (variation_i - nominal)^2), bin by bin.
    if not nominal:
        return None
    valid = [h for h in variations if h]
    if not valid:
        return None
    out = nominal.Clone(_NAMES.unique(name_prefix))
    out.SetDirectory(0)
    out.Reset("ICESM")
    for ib in range(1, nominal.GetNbinsX() + 1):
        nom = float(nominal.GetBinContent(ib))
        sigma2 = 0.0
        for varied in valid:
            delta = float(varied.GetBinContent(ib)) - nom
            sigma2 += delta * delta
        out.SetBinContent(ib, math.sqrt(max(0.0, sigma2)))
        out.SetBinError(ib, 0.0)
    return out


def add_positive_sigma_hist_shift(
    sigma_hist,
    down2: List[float],
    up2: List[float],
) -> None:
    if not sigma_hist:
        return
    for ib in range(1, sigma_hist.GetNbinsX() + 1):
        sigma = abs(float(sigma_hist.GetBinContent(ib)))
        down2[ib - 1] += sigma * sigma
        up2[ib - 1] += sigma * sigma


def make_delta_hist(varied, nominal, name_prefix: str):
    if not varied or not nominal:
        return None
    out = varied.Clone(_NAMES.unique(name_prefix))
    out.SetDirectory(0)
    out.Add(nominal, -1.0)
    return out


def prepare_year_hist(
    ROOT,
    cfg: Config,
    year: str,
    proc: str,
    signal_mass: float,
    edges: Sequence[float],
    scale: float,
    warnings: List[str],
    *,
    syst_suffix: str = "",
    syst_subdir: str = "RunSyst",
    report_missing: bool = True,
):
    h = load_year_hist(
        ROOT,
        cfg,
        year,
        proc,
        signal_mass,
        warnings,
        syst_suffix=syst_suffix,
        syst_subdir=syst_subdir,
        report_missing=report_missing,
    )
    if not h:
        return None
    h = rebin_hist(h, edges)
    apply_scale(h, scale)
    if proc == "tt":
        apply_scale(h, cfg.tt_norm)
    apply_bin_width_normalization(cfg, h)
    return h


def _missing_pair_sides(h_down, h_up) -> List[str]:
    missing: List[str] = []
    if not h_down:
        missing.append("Down")
    if not h_up:
        missing.append("Up")
    return missing


def _format_missing_by_year(missing_by_year: Dict[str, List[str]]) -> str:
    return ", ".join(
        f"{year}:{'/'.join(sides)}" for year, sides in missing_by_year.items()
    )


def _record_pair_status(
    summary: List[str],
    errors: List[str],
    source: str,
    process: str,
    missing_by_year: Dict[str, List[str]],
) -> None:
    key = f"{source}/{process}"
    if not missing_by_year:
        summary.append(f"{key}: OK")
        return
    detail = _format_missing_by_year(missing_by_year)
    summary.append(f"{key}: MISSING ({detail})")
    errors.append(
        f"Required systematic templates are missing for {key}: {detail}. "
        "The nominal template is substituted for each missing variation side in non-strict mode."
    )


def _record_indexed_status(
    summary: List[str],
    errors: List[str],
    source: str,
    process: str,
    found: int,
    expected: int,
    missing: Sequence[str],
) -> None:
    key = f"{source}/{process}"
    if found == expected:
        summary.append(f"{key}: OK ({found}/{expected})")
        return
    preview = ", ".join(missing[:8])
    if len(missing) > 8:
        preview += f", ... +{len(missing) - 8}"
    summary.append(f"{key}: MISSING ({found}/{expected}; {preview})")
    errors.append(
        f"Required indexed systematic templates are missing for {key}: "
        f"found {found}/{expected}; missing {preview}. "
        "The nominal era template is substituted in non-strict mode."
    )


def _finish_syst_audit(
    cfg: Config,
    warnings: List[str],
    title: str,
    summary: Sequence[str],
    errors: Sequence[str],
) -> None:
    if cfg.verbose_systematics:
        print(title)
        for item in summary:
            print(f"  - {item}")
    warnings.extend(errors)
    if cfg.strict and errors:
        shown = list(errors[:20])
        details = "\n".join(f"  - {item}" for item in shown)
        if len(errors) > len(shown):
            details += f"\n  - ... {len(errors) - len(shown)} more"
        raise RuntimeError(
            f"Strict systematic check failed with {len(errors)} missing requirement(s):\n{details}"
        )


def background_detector_processes(cfg: Config) -> List[str]:
    return ["tt", "ST", "Others"]


def background_lumi_processes(cfg: Config) -> List[str]:
    processes = ["tt", "ST", "Others"]
    if use_dy_mc(cfg):
        processes.append("DY")
    if use_qcd_mc(cfg):
        processes.append("QCD")
    return processes


def run_group(year: str) -> str:
    return "Run2" if year in RUN2_ERAS else "Run3"



def _scaled_delta(nominal, factor: float, name_prefix: str):
    if not nominal:
        return None
    out = nominal.Clone(_NAMES.unique(name_prefix))
    out.SetDirectory(0)
    out.Scale(float(factor) - 1.0)
    return out


def _load_indexed_theory_variations(
    ROOT,
    cfg: Config,
    years: Sequence[str],
    proc: str,
    nominal_by_year: Dict[str, Dict[str, object]],
    edges: Sequence[float],
    scale: float,
    prefix: str,
    count: int,
    source_label: str,
    summary: List[str],
    errors: List[str],
) -> List[object]:
    variations: List[object] = []
    found = 0
    missing: List[str] = []

    for idx in range(count):
        parts: List[object] = []
        for year in years:
            nominal = nominal_by_year.get(year, {}).get(proc)
            h_var = prepare_year_hist(
                ROOT,
                cfg,
                year,
                proc,
                -1.0,
                edges,
                scale,
                [],
                syst_suffix=f"{prefix}{idx}",
                syst_subdir="RunXSecSyst",
                report_missing=False,
            )
            if h_var:
                parts.append(h_var)
                found += 1
            else:
                missing.append(f"{year}/{prefix}{idx}")
                if nominal:
                    fallback = nominal.Clone(
                        _NAMES.unique(f"{source_label}_{proc}_{year}_{idx}_nominal")
                    )
                    fallback.SetDirectory(0)
                    parts.append(fallback)

        combined = sum_hists(parts, f"{source_label}_{proc}_{idx}_combined")
        if combined:
            variations.append(combined)

    _record_indexed_status(
        summary,
        errors,
        source_label,
        proc,
        found,
        len(years) * count,
        missing,
    )
    return variations


def _generator_theory_uncertainty(
    ROOT,
    cfg: Config,
    years: Sequence[str],
    bkg_nom: Dict[str, object],
    nominal_by_year: Dict[str, Dict[str, object]],
    edges: Sequence[float],
    scale: float,
    down2: List[float],
    up2: List[float],
    summary: List[str],
    errors: List[str],
) -> None:
    # PDF: NNPDF31 symmetric-Hessian quadrature.  One PDF nuisance is shared
    # by tt and ST, so their positive 1-sigma responses add linearly first.
    pdf_sigma_parts: List[object] = []
    for proc in THEORY_PROCESSES:
        nominal = bkg_nom.get(proc)
        if not nominal:
            continue
        variations = _load_indexed_theory_variations(
            ROOT, cfg, years, proc, nominal_by_year, edges, scale,
            PDF_ERROR_PREFIX, PDF_ERROR_COUNT, "PDF_error", summary, errors,
        )
        sigma_hist = hessian_sigma_hist(
            nominal, variations, f"pdf_hessian_sigma_{proc}"
        )
        if sigma_hist:
            pdf_sigma_parts.append(sigma_hist)

    add_positive_sigma_hist_shift(
        sum_hists(pdf_sigma_parts, "pdf_hessian_shared_tt_ST"),
        down2,
        up2,
    )

    # alpha_s: one shared nuisance across tt and ST.
    alphas_down_parts: List[object] = []
    alphas_up_parts: List[object] = []
    for proc in THEORY_PROCESSES:
        nominal = bkg_nom.get(proc)
        if not nominal:
            continue
        variations = _load_indexed_theory_variations(
            ROOT, cfg, years, proc, nominal_by_year, edges, scale,
            ALPHAS_PREFIX, 2, "PDF_alphas", summary, errors,
        )
        if len(variations) < 2:
            continue
        alphas_down_parts.append(
            make_delta_hist(variations[ALPHAS_PAIR[0]], nominal, f"alphas_{proc}_down")
        )
        alphas_up_parts.append(
            make_delta_hist(variations[ALPHAS_PAIR[1]], nominal, f"alphas_{proc}_up")
        )

    add_delta_pair_shift(
        sum_hists(alphas_down_parts, "alphas_shared_down"),
        sum_hists(alphas_up_parts, "alphas_shared_up"),
        down2,
        up2,
    )

    # Scale: audit all nine members, use only process-specific muF/muR pairs.
    for proc in THEORY_PROCESSES:
        nominal = bkg_nom.get(proc)
        if not nominal:
            continue
        variations = _load_indexed_theory_variations(
            ROOT, cfg, years, proc, nominal_by_year, edges, scale,
            SCALE_PREFIX, SCALE_COUNT, "PDF_scale", summary, errors,
        )
        if len(variations) < SCALE_COUNT:
            continue
        for direction, (down_idx, up_idx) in SCALE_PAIRS.items():
            delta_down = make_delta_hist(
                variations[down_idx], nominal, f"scale_{direction}_{proc}_down"
            )
            delta_up = make_delta_hist(
                variations[up_idx], nominal, f"scale_{direction}_{proc}_up"
            )
            add_delta_pair_shift(delta_down, delta_up, down2, up2)
            summary.append(
                f"QCDscale_{direction}/{proc}: OK "
                f"(PDFScale{down_idx}/PDFScale{up_idx}; correlated across eras)"
            )


def dy_linear_uncertainty(ROOT, cfg, years, by_year, edges, scale, down2, up2, summary):
    """Common signed-display shape band; final fit-bin physical bounds belong to Combine."""
    import dy_closure_shape as closure
    if not (is_mass_variable(cfg) and cfg.jet_mode == 'bjet' and canonical_dilepton_sign(cfg.dilepton_sign) == 'OS'
            and not use_dy_mc(cfg) and abs(edges[0]-11.) < 1e-7 and abs(edges[-1]-80.) < 1e-7):
        raise ValueError('--dy-shape-model linear requires OS BJet DD DY with plotting edges spanning exactly 11--80 GeV')
    ups, downs = [], []
    for year in years:
        filename = os.path.join(root_dir_for_year(cfg, year), cfg.dy_data_driven_file)
        root_file = ROOT.TFile.Open(filename)
        if not root_file or root_file.IsZombie():
            raise ValueError('Missing DY file: '+filename)
        try:
            source, weighted, meta = closure.read_inputs(root_file)
            raw = rebin_hist(weighted, edges)
            raw.SetDirectory(0)
        finally:
            root_file.Close()
        nominal = by_year[year]['DY']
        apply_scale(raw, scale*period_prediction_scale(cfg, year))
        # Weighted source is pre-NF; obtain the same fixed NF as nominal.
        nf, error = read_hist(ROOT, filename, DY_AUX_NF_AMC_PATH)
        if error or not nf:
            raise ValueError('Missing DY NF scalar for linear closure')
        raw.Scale(float(nf.GetBinContent(1)))
        widths = [nominal.GetBinWidth(i) if cfg.divide_by_bin_width else 1. for i in range(1,nominal.GetNbinsX()+1)]
        total = sum(nominal.GetBinContent(i)*w for i,w in enumerate(widths,1))
        raw_total = float(raw.Integral())
        if total <= 0 or raw_total <= 0:
            raise ValueError('Linear DY display shape requires positive full-domain signed integral')
        raw.Scale(total/raw_total)
        apply_bin_width_normalization(cfg, raw)
        delta = raw.Clone(_NAMES.unique('DYClosureDelta_'+year)); delta.SetDirectory(0)
        delta.Add(nominal, -1.)
        ups.append(delta)
        opposite = delta.Clone(_NAMES.unique('DYClosureDown_'+year)); opposite.SetDirectory(0); opposite.Scale(-1.)
        downs.append(opposite)
        norm_down = nominal.Clone(_NAMES.unique('DYNormDown_'+year)); norm_down.SetDirectory(0); norm_down.Scale(1./cfg.dy_norm_prior-1.)
        norm_up = nominal.Clone(_NAMES.unique('DYNormUp_'+year)); norm_up.SetDirectory(0); norm_up.Scale(cfg.dy_norm_prior-1.)
        add_delta_pair_shift(norm_down, norm_up, down2, up2)
        summary.append(f'DY in-situ prior/{year}: lnN {cfg.dy_norm_prior:g}; NFStat/NFModel replaced; source statistics retained once')
    add_delta_pair_shift(sum_hists(downs,'DYClosureDown'), sum_hists(ups,'DYClosureUp'), down2, up2)
    summary.append('DYClosureLinear: common across eras; signed-display integrals preserved; '+str(closure.configuration()))


def bkg_syst_uncertainty(
    ROOT,
    cfg: Config,
    years: Sequence[str],
    bkg_nom: Dict[str, object],
    bkg_nom_by_year: Dict[str, Dict[str, object]],
    bkg_total,
    edges: Sequence[float],
    scale: float,
    warnings: List[str],
    qcd_norm_factor: float = 1.0,
    qcd_transfers: Optional[Dict[str, dict]] = None,
) -> Uncertainty:
    n = bkg_total.GetNbinsX()
    down2 = [0.0] * n
    up2 = [0.0] * n

    if not cfg.draw_systematics:
        return zero_uncertainty(n)

    summary: List[str] = []
    errors: List[str] = []
    exp_processes = background_detector_processes(cfg)

    # Match Combine: PU/muon ID/muon scale share a nuisance within each run;
    # JES/JER/muon trigger remain independent by era. Processes move coherently.
    for syst_name, (down_suffix, up_suffix) in EXP_SYST.items():
        missing_by_proc: Dict[str, Dict[str, List[str]]] = {proc: {} for proc in exp_processes}
        groups = ([[year for year in years if run_group(year) == group]
                   for group in ("Run2", "Run3")]
                  if syst_name in {"pu", "mu_id_sf", "mu_scale"}
                  else [[year] for year in years])
        for group_years in groups:
            if not group_years:
                continue
            group_label = run_group(group_years[0]) if syst_name in {"pu", "mu_id_sf", "mu_scale"} else group_years[0]
            delta_down_parts: List[object] = []
            delta_up_parts: List[object] = []
            for year in group_years:
                for proc in exp_processes:
                    nominal = bkg_nom_by_year.get(year, {}).get(proc)
                    h_down = prepare_year_hist(
                        ROOT, cfg, year, proc, -1.0, edges, scale, warnings,
                        syst_suffix=down_suffix, report_missing=False,
                    )
                    h_up = prepare_year_hist(
                        ROOT, cfg, year, proc, -1.0, edges, scale, warnings,
                        syst_suffix=up_suffix, report_missing=False,
                    )
                    missing = _missing_pair_sides(h_down, h_up)
                    if not nominal:
                        missing_by_proc[proc][year] = ["Nominal"]
                        continue
                    if missing:
                        missing_by_proc[proc][year] = missing
                    h_down = h_down or nominal
                    h_up = h_up or nominal
                    delta_down_parts.append(
                        make_delta_hist(h_down, nominal, f"{syst_name}_{proc}_{year}_down_delta")
                    )
                    delta_up_parts.append(
                        make_delta_hist(h_up, nominal, f"{syst_name}_{proc}_{year}_up_delta")
                    )

            add_delta_pair_shift(
                sum_hists(delta_down_parts, f"{syst_name}_{group_label}_down_delta"),
                sum_hists(delta_up_parts, f"{syst_name}_{group_label}_up_delta"),
                down2,
                up2,
            )

        for proc in exp_processes:
            _record_pair_status(summary, errors, syst_name, proc, missing_by_proc[proc])

    # L1 ECAL/muon prefiring exists in 2016pre/postVFP, 2017 and 2018 and is treated
    # as an era-specific source.
    for year in years:
        if year not in {"2016preVFP", "2016postVFP", "2017", "2018"}:
            continue
        down_suffix, up_suffix = L1_PREFIRE_SYST
        missing_by_proc: Dict[str, Dict[str, List[str]]] = {proc: {} for proc in exp_processes}
        delta_down_parts: List[object] = []
        delta_up_parts: List[object] = []
        for proc in exp_processes:
            nominal = bkg_nom_by_year.get(year, {}).get(proc)
            h_down = prepare_year_hist(
                ROOT, cfg, year, proc, -1.0, edges, scale, warnings,
                syst_suffix=down_suffix, report_missing=False,
            )
            h_up = prepare_year_hist(
                ROOT, cfg, year, proc, -1.0, edges, scale, warnings,
                syst_suffix=up_suffix, report_missing=False,
            )
            missing = _missing_pair_sides(h_down, h_up)
            if not nominal:
                missing_by_proc[proc][year] = ["Nominal"]
                continue
            if missing:
                missing_by_proc[proc][year] = missing
            h_down = h_down or nominal
            h_up = h_up or nominal
            delta_down_parts.append(make_delta_hist(h_down, nominal, f"prefire_{proc}_{year}_down"))
            delta_up_parts.append(make_delta_hist(h_up, nominal, f"prefire_{proc}_{year}_up"))

        add_delta_pair_shift(
            sum_hists(delta_down_parts, f"prefire_{year}_down"),
            sum_hists(delta_up_parts, f"prefire_{year}_up"),
            down2,
            up2,
        )
        for proc in exp_processes:
            _record_pair_status(summary, errors, f"l1prefire_{year}", proc, missing_by_proc[proc])

    # BTV uncorrelated components are independent for every era.
    for syst_name, (down_suffix, up_suffix) in BTAG_UNCORR_SYST.items():
        missing_by_proc: Dict[str, Dict[str, List[str]]] = {proc: {} for proc in exp_processes}
        for year in years:
            delta_down_parts: List[object] = []
            delta_up_parts: List[object] = []
            for proc in exp_processes:
                nominal = bkg_nom_by_year.get(year, {}).get(proc)
                h_down = prepare_year_hist(
                    ROOT, cfg, year, proc, -1.0, edges, scale, warnings,
                    syst_suffix=down_suffix, report_missing=False,
                )
                h_up = prepare_year_hist(
                    ROOT, cfg, year, proc, -1.0, edges, scale, warnings,
                    syst_suffix=up_suffix, report_missing=False,
                )
                missing = _missing_pair_sides(h_down, h_up)
                if not nominal:
                    missing_by_proc[proc][year] = ["Nominal"]
                    continue
                if missing:
                    missing_by_proc[proc][year] = missing
                h_down = h_down or nominal
                h_up = h_up or nominal
                delta_down_parts.append(make_delta_hist(h_down, nominal, f"{syst_name}_{proc}_{year}_down"))
                delta_up_parts.append(make_delta_hist(h_up, nominal, f"{syst_name}_{proc}_{year}_up"))
            add_delta_pair_shift(
                sum_hists(delta_down_parts, f"{syst_name}_{year}_down"),
                sum_hists(delta_up_parts, f"{syst_name}_{year}_up"),
                down2,
                up2,
            )
        for proc in exp_processes:
            _record_pair_status(summary, errors, syst_name, proc, missing_by_proc[proc])

    # BTV correlated components are shared within Run 2 and within Run 3, while
    # Run-2 and Run-3 components remain independent from each other.
    for syst_name, (down_suffix, up_suffix) in BTAG_CORR_SYST.items():
        missing_by_proc: Dict[str, Dict[str, List[str]]] = {proc: {} for proc in exp_processes}
        for group in ("Run2", "Run3"):
            group_years = [year for year in years if run_group(year) == group]
            if not group_years:
                continue
            delta_down_parts: List[object] = []
            delta_up_parts: List[object] = []
            for year in group_years:
                for proc in exp_processes:
                    nominal = bkg_nom_by_year.get(year, {}).get(proc)
                    h_down = prepare_year_hist(
                        ROOT, cfg, year, proc, -1.0, edges, scale, warnings,
                        syst_suffix=down_suffix, report_missing=False,
                    )
                    h_up = prepare_year_hist(
                        ROOT, cfg, year, proc, -1.0, edges, scale, warnings,
                        syst_suffix=up_suffix, report_missing=False,
                    )
                    missing = _missing_pair_sides(h_down, h_up)
                    if not nominal:
                        missing_by_proc[proc][year] = ["Nominal"]
                        continue
                    if missing:
                        missing_by_proc[proc][year] = missing
                    h_down = h_down or nominal
                    h_up = h_up or nominal
                    delta_down_parts.append(make_delta_hist(h_down, nominal, f"{syst_name}_{proc}_{year}_down"))
                    delta_up_parts.append(make_delta_hist(h_up, nominal, f"{syst_name}_{proc}_{year}_up"))
            add_delta_pair_shift(
                sum_hists(delta_down_parts, f"{syst_name}_{group}_down"),
                sum_hists(delta_up_parts, f"{syst_name}_{group}_up"),
                down2,
                up2,
            )
        for proc in exp_processes:
            _record_pair_status(summary, errors, syst_name, proc, missing_by_proc[proc])

    # Data-driven QCD nuisances are independent by era.
    # QCD_norm remains the ordinary pair.  QCD_shape follows the final additive
    # absolute-yield Gaussian: sigma=max(|down-nom|, |up-nom|), symmetrically.
    if not use_qcd_mc(cfg):
        for syst_name, (down_suffix, up_suffix) in QCD_SYST.items():
            missing_by_year: Dict[str, List[str]] = {}
            for year in years:
                nominal = bkg_nom_by_year.get(year, {}).get("QCD")
                h_down = prepare_year_hist(
                    ROOT, cfg, year, "QCD", -1.0, edges, scale, warnings,
                    syst_suffix=down_suffix, report_missing=False,
                )
                h_up = prepare_year_hist(
                    ROOT, cfg, year, "QCD", -1.0, edges, scale, warnings,
                    syst_suffix=up_suffix, report_missing=False,
                )
                missing = _missing_pair_sides(h_down, h_up)
                if not nominal:
                    missing_by_year[year] = ["Nominal"]
                    continue
                if missing:
                    missing_by_year[year] = missing
                h_down = h_down or nominal
                h_up = h_up or nominal

                if syst_name == "QCD_norm" and qcd_transfers and year in qcd_transfers and not missing:
                    data_low, mc_low, _ = qcd_transfer_factors(qcd_transfers[year])
                    kappa = math.exp(abs(math.log(data_low / mc_low)))
                    for varied, factor in ((h_down, 1.0 / kappa), (h_up, kappa)):
                        if any(not math.isclose(varied.GetBinContent(ib), nominal.GetBinContent(ib) * factor,
                                                rel_tol=1e-5, abs_tol=1e-280)
                               for ib in range(1, n + 1)):
                            errors.append(f"QCD_norm/QCD/{year}: templates disagree with the stored data/MC log-symmetric factor; regenerate matching files.")
                            break
                    summary.append(f"QCD_norm/QCD/{year}: expected kappa={kappa:.6g} from R_data(low)/R_MC(low)")

                delta_down = make_delta_hist(
                    h_down, nominal, f"{syst_name}_{year}_down_delta"
                )
                delta_up = make_delta_hist(
                    h_up, nominal, f"{syst_name}_{year}_up_delta"
                )
                if syst_name == "QCD_shape":
                    add_symmetric_delta_pair_shift(delta_down, delta_up, down2, up2)
                else:
                    add_delta_pair_shift(delta_down, delta_up, down2, up2)
            _record_pair_status(summary, errors, syst_name, "QCD", missing_by_year)

    # Data-driven DY NF-mode uncertainties.
    #
    # LightJetStat is already contained in the nominal DY histogram bin errors
    # and therefore in bkg_stat_uncertainty().  NFStat is independent by era.
    # NFModel is the symmetric aMC@NLO-vs-MG NF difference, treated as one
    # coherent nuisance within Run 2 and one coherent nuisance within Run 3.
    if not use_dy_mc(cfg):
        model_delta_by_group: Dict[str, List[object]] = {"Run2": [], "Run3": []}
        nf_errors: List[str] = []

        for year in years:
            nominal = bkg_nom_by_year.get(year, {}).get("DY")
            filename = os.path.join(
                root_dir_for_year(cfg, year), cfg.dy_data_driven_file
            )
            h_amc, err_amc = read_hist(ROOT, filename, DY_AUX_NF_AMC_PATH)
            h_mg, err_mg = read_hist(ROOT, filename, DY_AUX_NF_MG_PATH)
            source, err_source = read_hist(ROOT, filename, "DYAux/LightJetSource")

            if not nominal:
                nf_errors.append(f"{year}: missing nominal DY")
                continue
            if err_amc or not h_amc:
                nf_errors.append(f"{year}: {err_amc or 'missing NF_aMC'}")
                continue
            if err_mg or not h_mg:
                nf_errors.append(f"{year}: {err_mg or 'missing NF_MG'}")
                continue
            if err_source or not source:
                nf_errors.append(f"{year}: {err_source or 'missing LightJetSource'}")
                continue
            if h_amc.GetNbinsX() != 1 or h_mg.GetNbinsX() != 1:
                nf_errors.append(f"{year}: NF metadata must be single-bin scalars")
                continue

            nf_amc = float(h_amc.GetBinContent(1))
            nf_amc_error = abs(float(h_amc.GetBinError(1)))
            nf_mg = float(h_mg.GetBinContent(1))
            if nf_amc <= 0.0 or not math.isfinite(nf_amc):
                nf_errors.append(f"{year}: invalid NF_aMC={nf_amc}")
                continue
            if nf_mg <= 0.0 or not math.isfinite(nf_mg):
                nf_errors.append(f"{year}: invalid NF_MG={nf_mg}")
                continue
            if not math.isfinite(nf_amc_error):
                nf_errors.append(f"{year}: invalid NF_aMC statistical error")
                continue

            source = rebin_hist(source, edges)
            apply_scale(source, scale * nf_amc * period_prediction_scale(cfg, year))
            apply_bin_width_normalization(cfg, source)
            if any(not math.isclose(getter(source, ib), getter(nominal, ib), rel_tol=1e-5, abs_tol=1e-280)
                   for getter in (lambda h, ib: h.GetBinContent(ib), lambda h, ib: h.GetBinError(ib))
                   for ib in range(1, n + 1)):
                nf_errors.append(f"{year}: DY central/LightJetStat disagree with LightJetSource * aMC NF; regenerate matching files")
                continue
            summary.append(f"DY_NF_factorisation/DY/{year}: OK (source * aMC NF; LightJetStat retained once)")

            # aMC finite-MC statistical uncertainty: independent era by era.
            if cfg.dy_shape_model == "linear":
                continue  # DY in-situ prior and closure are added below.
            rel_stat = nf_amc_error / nf_amc
            add_symmetric_hist_shift(nominal, rel_stat, down2, up2)
            summary.append(
                f"DY_NFStat/DY/{year}: OK (rel={rel_stat:.4g})"
            )

            # Generator modelling: same nuisance direction within each run,
            # while its response magnitude may differ by era.
            rel_model = abs(nf_mg / nf_amc - 1.0)
            delta = nominal.Clone(_NAMES.unique(f"DY_NFModel_{year}"))
            delta.SetDirectory(0)
            delta.Scale(rel_model)
            model_delta_by_group[run_group(year)].append(delta)
            summary.append(
                f"DY_NFModel/DY/{year}: OK (rel={rel_model:.4g})"
            )

        for group, pieces in model_delta_by_group.items():
            if not pieces:
                continue
            add_symmetric_delta_hist(
                sum_hists(pieces, f"DY_NFModel_{group}_delta"), down2, up2
            )
            summary.append(f"DY_NFModel/DY/{group}: correlated across group")

        if nf_errors:
            detail = "; ".join(nf_errors)
            errors.append(
                "Missing/invalid data-driven DY NF metadata: " + detail
            )
            summary.append("DY_NF_metadata/DY: MISSING (" + detail + ")")
        else:
            summary.append("DY_NF_metadata/DY: OK")
    if cfg.dy_shape_model == 'linear':
        dy_linear_uncertainty(ROOT, cfg, years, bkg_nom_by_year, edges, scale, down2, up2, summary)
    # Final generator theory: tt/ST only.  No generic tt_xsec or ST_xsec.
    _generator_theory_uncertainty(
        ROOT,
        cfg,
        years,
        bkg_nom,
        bkg_nom_by_year,
        edges,
        scale,
        down2,
        up2,
        summary,
        errors,
    )

    # One common tt-mass nuisance; 13 and 13.6 TeV use their corresponding
    # Top++ response factors, but the nuisance direction is shared.
    tt_mass_down_parts: List[object] = []
    tt_mass_up_parts: List[object] = []
    for year in years:
        nominal = bkg_nom_by_year.get(year, {}).get("tt")
        if not nominal:
            continue
        down_factor, up_factor = TT_MASS_FACTORS[run_group(year)]
        tt_mass_down_parts.append(_scaled_delta(nominal, down_factor, f"tt_mass_{year}_down"))
        tt_mass_up_parts.append(_scaled_delta(nominal, up_factor, f"tt_mass_{year}_up"))
    add_delta_pair_shift(
        sum_hists(tt_mass_down_parts, "tt_mass_down_combined"),
        sum_hists(tt_mass_up_parts, "tt_mass_up_combined"),
        down2,
        up2,
    )
    summary.append("tt_mass/tt: OK (common nuisance, energy-dependent response)")

    # Lumi POG Cholesky components, with the same coefficients as Combine.
    for component, coefficients in LUMI_NUISANCES.items():
        down_parts: List[object] = []
        up_parts: List[object] = []
        for year in years:
            kappa = coefficients.get(lumi_group(year))
            if kappa is None:
                continue
            for proc in background_lumi_processes(cfg):
                h = bkg_nom_by_year.get(year, {}).get(proc)
                if h:
                    down_parts.append(_scaled_delta(h, 1.0 / kappa, f"{component}_{proc}_{year}_down"))
                    up_parts.append(_scaled_delta(h, kappa, f"{component}_{proc}_{year}_up"))
        if up_parts:
            add_delta_pair_shift(sum_hists(down_parts, f"mc_{component}_down"),
                                 sum_hists(up_parts, f"mc_{component}_up"), down2, up2)
            summary.append(f"{component}/MC: OK (multiyear Cholesky component)")

    _finish_syst_audit(
        cfg,
        warnings,
        "[syst-check] non-stat background uncertainty sources",
        summary,
        errors,
    )
    return Uncertainty(low=[math.sqrt(x) for x in down2], high=[math.sqrt(x) for x in up2])


def total_uncertainty(stat: Uncertainty, syst: Uncertainty) -> Uncertainty:
    n = len(stat.low)
    return Uncertainty(
        low=[math.sqrt(stat.low[i] ** 2 + syst.low[i] ** 2) for i in range(n)],
        high=[math.sqrt(stat.high[i] ** 2 + syst.high[i] ** 2) for i in range(n)],
    )


def build_plot_inputs(ROOT, cfg: Config, norm: str, edges: Sequence[float]) -> PlotInputs:
    years = years_for_era(cfg.era)
    lumi_pb = selected_period_lumi_fb(cfg) * 1000.0 if cfg.data_period else lumi_pb_for_years(years)
    scale = plot_scale(cfg, norm, lumi_pb)
    out = PlotInputs(years=years, lumi_pb=lumi_pb)
    # Calibrate QCD with the nominal ttbar prediction before applying ttbar variations.
    vary_tt = cfg.top_pt_reweight or cfg.tt_norm != 1.0
    loading_cfg = replace(cfg, top_pt_reweight=False, tt_norm=1.0) if vary_tt else cfg
    if cfg.data_period and (not use_qcd_mc(cfg) or not use_dy_mc(cfg)):
        print("[period-DD] QCD/DY DD use luminosity-scaled full-era templates and uncertainties; "
              "full-era transfer/NF retained; no period-specific fit or calibration.")

    bkg_by_year: Dict[str, Dict[str, object]] = {year: {} for year in years}
    for year in years:
        for proc in BKG_PROCESSES:
            h = prepare_year_hist(
                ROOT, loading_cfg, year, proc, -1.0, edges, scale, out.warnings
            )
            if h:
                bkg_by_year[year][proc] = h
    out.bkg_by_year = bkg_by_year

    for proc in BKG_PROCESSES:
        h = sum_hists(
            [bkg_by_year.get(year, {}).get(proc) for year in years],
            f"{proc}_combined",
        )
        if not h:
            raise RuntimeError(f"No nominal histogram loaded for {proc}")
        out.bkg[proc] = h

    data_parts: List[object] = []
    for year in years:
        h_data = prepare_year_hist(
            ROOT, cfg, year, "data", -1.0, edges, scale, out.warnings
        )
        if h_data:
            data_parts.append(h_data)
    out.data = sum_hists(data_parts, "data_combined")

    # For QCD MC, derive one common normalisation factor for the complete
    # selected era group and apply it to both the combined and per-era QCD
    # templates. For blinded mass validation use native low-mass histograms:
    # display xmin/xmax/rebinning must not change the calibration.
    qcd_factor = None
    if qcd_mc_uses_low_mass_anchor(cfg):
        native_parts = {proc: [] for proc in (*BKG_PROCESSES, "data")}
        for year in years:
            for proc in native_parts:
                h = load_year_hist(ROOT, loading_cfg, year, proc, -1.0, out.warnings)
                if not h:
                    raise RuntimeError(f"{year}: missing {proc} native mass histogram for QCD-MC normalisation.")
                native_parts[proc].append(h)
        native_hists = {proc: sum_hists(parts, f"{proc}_qcd_norm_native")
                        for proc, parts in native_parts.items()}
        qcd_factor = qcd_normalisation_factor(
            replace(cfg, divide_by_bin_width=False), native_hists["data"],
            {proc: native_hists[proc] for proc in BKG_PROCESSES}, out.warnings,
        )
    out.qcd_normalisation_factor = apply_qcd_normalisation(
        cfg, out.bkg, bkg_by_year, out.data, out.warnings, factor=qcd_factor
    )
    if vary_tt:
        for year in years:
            h_tt = prepare_year_hist(
                ROOT, cfg, year, "tt", -1.0, edges, scale, out.warnings
            )
            if h_tt:
                bkg_by_year[year]["tt"] = h_tt
        out.bkg["tt"] = sum_hists([bkg_by_year[y].get("tt") for y in years], "tt_varied")
    if cfg.top_pt_reweight:
        print("[TopPtReweight] Replaced ttbar only; other backgrounds and nominal QCD normalisation retained.")
    out.bkg_total = sum_background_hists(out.bkg, "bkg_total")
    if cfg.qcd_normalisation_diagnostics:
        write_qcd_normalisation_diagnostics(ROOT, cfg, years, out.qcd_normalisation_factor)

    signal_draw_scale = signal_scale(cfg) * scale
    signal_masses = cfg.signal_masses if (cfg.draw_signal and is_mass_variable(cfg)) else []
    for mass in signal_masses:
        nominal_by_year: Dict[str, object] = {}
        for year in years:
            h_sig = prepare_year_hist(
                ROOT,
                cfg,
                year,
                "sig",
                mass,
                edges,
                signal_draw_scale,
                out.warnings,
            )
            if h_sig:
                nominal_by_year[year] = h_sig

        h_total = sum_hists(
            [nominal_by_year.get(year) for year in years],
            f"sig_M{mass_label(mass)}_combined",
        )
        if not h_total:
            continue
        out.signals.append((mass, h_total))
    out.signals.sort(key=lambda x: x[0])

    out.stat = bkg_stat_uncertainty(cfg, out.bkg)
    out.stat = add_qcd_stat_uncertainty(ROOT, cfg, years, bkg_by_year, out.stat, scale, out.qcd_transfers)
    if cfg.draw_systematics:
        out.syst = bkg_syst_uncertainty(
            ROOT,
            cfg,
            years,
            out.bkg,
            bkg_by_year,
            out.bkg_total,
            edges,
            scale,
            out.warnings,
            qcd_norm_factor=out.qcd_normalisation_factor,
            qcd_transfers=out.qcd_transfers,
        )
        out.total = total_uncertainty(out.stat, out.syst)
    else:
        # Stat-only validation mode: do not inspect or open RunSyst/ or
        # RunXSecSyst/ at all.
        out.syst = zero_uncertainty(out.bkg_total.GetNbinsX())
        out.total = out.stat
    return out

def make_unc_graph(ROOT, h, unc: Uncertainty, name: str):
    n = h.GetNbinsX()
    g = ROOT.TGraphAsymmErrors(n)
    g.SetName(_NAMES.unique(name))
    for ib in range(1, n + 1):
        i = ib - 1
        x = h.GetXaxis().GetBinCenter(ib)
        ex = 0.5 * h.GetXaxis().GetBinWidth(ib)
        y = h.GetBinContent(ib)
        g.SetPoint(i, x, y)
        g.SetPointError(i, ex, ex, max(0.0, unc.low[i]), max(0.0, unc.high[i]))
    return g


def make_ratio_unc_graph(ROOT, h, unc: Uncertainty, name: str):
    n = h.GetNbinsX()
    g = ROOT.TGraphAsymmErrors(n)
    g.SetName(_NAMES.unique(name))
    for ib in range(1, n + 1):
        i = ib - 1
        x = h.GetXaxis().GetBinCenter(ib)
        ex = 0.5 * h.GetXaxis().GetBinWidth(ib)
        y = h.GetBinContent(ib)
        el = unc.low[i] / y if y > 0.0 else 0.0
        eh = unc.high[i] / y if y > 0.0 else 0.0
        g.SetPoint(i, x, 1.0)
        g.SetPointError(i, ex, ex, max(0.0, el), max(0.0, eh))
    return g


def make_band_outline_graph(ROOT, h, unc: Uncertainty, name: str, *, ratio: bool = False):
    if not h:
        return None
    n = h.GetNbinsX()
    if n <= 0:
        return None
    g = ROOT.TGraph(4 * n + 1)
    g.SetName(_NAMES.unique(name))
    ip = 0
    for ib in range(1, n + 1):
        i = ib - 1
        x_low = h.GetXaxis().GetBinLowEdge(ib)
        x_up = h.GetXaxis().GetBinUpEdge(ib)
        y = h.GetBinContent(ib)
        central = 1.0 if ratio else y
        err = (unc.high[i] / y if y > 0.0 else 0.0) if ratio else unc.high[i]
        y_up = central + max(0.0, err)
        g.SetPoint(ip, x_low, y_up)
        ip += 1
        g.SetPoint(ip, x_up, y_up)
        ip += 1
    for ib in range(n, 0, -1):
        i = ib - 1
        x_low = h.GetXaxis().GetBinLowEdge(ib)
        x_up = h.GetXaxis().GetBinUpEdge(ib)
        y = h.GetBinContent(ib)
        central = 1.0 if ratio else y
        err = (unc.low[i] / y if y > 0.0 else 0.0) if ratio else unc.low[i]
        y_low = max(0.0, central - max(0.0, err))
        g.SetPoint(ip, x_up, y_low)
        ip += 1
        g.SetPoint(ip, x_low, y_low)
        ip += 1
    # Close the polygon without calling TGraph::GetPoint.  Different PyROOT
    # versions expose GetPoint either as a tuple-returning method or as a
    # C++-style pass-by-reference call, and some CMSSW builds require
    # ctypes.c_double for the latter.  The first point is known directly from
    # the first bin, so storing it avoids the PyROOT API ambiguity entirely.
    first_x = h.GetXaxis().GetBinLowEdge(1)
    first_central = 1.0 if ratio else h.GetBinContent(1)
    if ratio:
        y_first = h.GetBinContent(1)
        first_err = unc.high[0] / y_first if y_first > 0.0 else 0.0
    else:
        first_err = unc.high[0]
    first_y = first_central + max(0.0, first_err)
    g.SetPoint(ip, first_x, first_y)
    return g


def make_data_graph(ROOT, cfg: Config, norm: str, lumi_pb: float, data, bkg_total):
    asimov = cfg.blind and cfg.blind_point_mode == "asimov"
    toy = cfg.blind and cfg.blind_point_mode == "toy"
    source = bkg_total if (asimov or toy) else data
    if not source:
        return None

    bins: List[int] = []
    for ib in range(1, source.GetNbinsX() + 1):
        if cfg.blind and not asimov and not toy and is_mass_variable(cfg):
            high_edge = source.GetXaxis().GetBinUpEdge(ib)
            low_edge = source.GetXaxis().GetBinLowEdge(ib)
            if high_edge > cfg.blind_low + 1.0e-9 and low_edge < cfg.blind_high:
                continue
        bins.append(ib)

    if not bins:
        return None

    rng = ROOT.TRandom3(int(cfg.toy_seed))
    scale = plot_scale(cfg, norm, lumi_pb)
    g = ROOT.TGraphAsymmErrors(len(bins))
    g.SetName(_NAMES.unique("data_graph"))

    for i, ib in enumerate(bins):
        x = source.GetXaxis().GetBinCenter(ib)
        ex = 0.5 * source.GetXaxis().GetBinWidth(ib)
        y = source.GetBinContent(ib)
        ey = 0.0 if asimov else source.GetBinError(ib)

        if toy:
            unit_scale = scale
            if cfg.divide_by_bin_width:
                unit_scale /= source.GetXaxis().GetBinWidth(ib)
            mean_events = max(0.0, y / unit_scale) if unit_scale > 0.0 else max(0.0, y)
            toy_events = rng.PoissonD(mean_events)
            y = toy_events * unit_scale if unit_scale > 0.0 else toy_events
            ey = math.sqrt(toy_events) * unit_scale if unit_scale > 0.0 else math.sqrt(toy_events)

        g.SetPoint(i, x, y)
        g.SetPointError(i, ex, ex, ey, ey)
    return g


def graph_point(g, i: int) -> Tuple[float, float]:
    """Return one TGraph point for both modern and legacy PyROOT bindings."""
    try:
        point = g.GetPoint(i)
        if isinstance(point, tuple) and len(point) >= 2:
            return float(point[0]), float(point[1])
    except TypeError:
        pass

    # CMSSW/PyROOT builds that expose only the C++ signature
    # GetPoint(Int_t, Double_t&, Double_t&) require ctypes.c_double for the
    # pass-by-reference Double_t arguments.  ROOT.Double and plain floats fail
    # in those builds.
    import ctypes
    x = ctypes.c_double(0.0)
    y = ctypes.c_double(0.0)
    g.GetPoint(int(i), x, y)
    return float(x.value), float(y.value)


def make_ratio_graph(ROOT, data_graph, bkg_total):
    if not data_graph or not bkg_total:
        return None
    n = data_graph.GetN()
    g = ROOT.TGraphAsymmErrors(n)
    g.SetName(_NAMES.unique("ratio_graph"))
    for i in range(n):
        x, y = graph_point(data_graph, i)
        ib = bkg_total.GetXaxis().FindFixBin(x)
        den = bkg_total.GetBinContent(ib)
        ratio = y / den if den > 0.0 else 0.0
        eyl = data_graph.GetErrorYlow(i) / den if den > 0.0 else 0.0
        eyh = data_graph.GetErrorYhigh(i) / den if den > 0.0 else 0.0
        g.SetPoint(i, x, ratio)
        g.SetPointError(i, data_graph.GetErrorXlow(i), data_graph.GetErrorXhigh(i), eyl, eyh)
    return g


def set_readable_cms_style(ROOT) -> None:
    style = ROOT.TStyle("ReadableCMSPy", "Readable CMS style for dimuon mass")
    style.SetCanvasBorderMode(0)
    style.SetCanvasColor(0)
    style.SetFrameBorderMode(0)
    style.SetFrameFillColor(0)
    style.SetPadBorderMode(0)
    style.SetPadColor(0)
    style.SetStatColor(0)
    style.SetOptStat(0)
    style.SetOptTitle(0)
    style.SetPadTopMargin(0.09)
    style.SetPadRightMargin(0.05)
    style.SetPadBottomMargin(0.13)
    style.SetPadLeftMargin(0.120)
    font = 42
    style.SetTextFont(font)
    style.SetLabelFont(font, "x")
    style.SetLabelFont(font, "y")
    style.SetTitleFont(font, "x")
    style.SetTitleFont(font, "y")
    style.SetLabelSize(0.040, "x")
    style.SetLabelSize(0.040, "y")
    style.SetTitleSize(0.045, "x")
    style.SetTitleSize(0.045, "y")
    style.SetTitleOffset(1.05, "x")
    style.SetTitleOffset(1.05, "y")
    style.SetPadTickX(1)
    style.SetPadTickY(1)
    style.SetEndErrorSize(0)
    style.SetErrorX(0.5)
    style.SetNdivisions(510, "x")
    style.SetNdivisions(510, "y")
    style.cd()
    ROOT.gROOT.SetStyle("ReadableCMSPy")
    ROOT.gROOT.ForceStyle()
    ROOT.TGaxis.SetMaxDigits(3)


def style_bkg_hist(ROOT, h, proc: str) -> None:
    colors = process_fill_color(ROOT)
    h.SetFillColor(colors[proc])
    h.SetLineColor(ROOT.kBlack)
    h.SetLineWidth(1)


def style_signal_hist(h, color: int, idx: int) -> None:
    h.SetFillStyle(0)
    h.SetLineColor(color)
    h.SetLineWidth(3)
    #h.SetLineStyle(1 + (idx % 4))
    h.SetLineStyle(1)


def style_data_graph(ROOT, g, cfg: Config) -> None:
    if not g:
        return
    g.SetMarkerStyle(24 if cfg.blind and cfg.blind_point_mode in {"asimov", "toy"} else 20)
    g.SetMarkerSize(0.7)
    g.SetMarkerColor(ROOT.kBlack)
    g.SetLineColor(ROOT.kBlack)
    g.SetLineWidth(1)


def style_unc_graph(ROOT, g, kind: str) -> None:
    if not g:
        return
    if kind == "total":
        g.SetFillColorAlpha(ROOT.kGray + 1, 0.30)
        g.SetLineColor(ROOT.kGray + 2)
        g.SetLineWidth(1)
        g.SetFillStyle(1001)
    elif kind == "stat":
        g.SetFillColor(ROOT.kGray + 3)
        g.SetLineColor(ROOT.kGray + 3)
        g.SetLineWidth(1)
        g.SetFillStyle(3354)


def style_band_outline(ROOT, g) -> None:
    if not g:
        return
    g.SetLineColor(ROOT.kGray + 1)
    g.SetLineWidth(1)
    g.SetLineStyle(1)
    g.SetFillStyle(0)


def hist_max_with_error(h, unc: Optional[Uncertainty] = None) -> float:
    if not h:
        return 0.0
    out = 0.0
    for ib in range(1, h.GetNbinsX() + 1):
        y = h.GetBinContent(ib)
        if unc and len(unc.high) >= ib:
            y += unc.high[ib - 1]
        else:
            y += h.GetBinError(ib)
        out = max(out, y)
    return out


def hist_min_positive(h) -> float:
    if not h:
        return 0.0
    out = 1.0e100
    for ib in range(1, h.GetNbinsX() + 1):
        y = h.GetBinContent(ib)
        if 0.0 < y < out:
            out = y
    return out if out < 1.0e99 else 0.0


def graph_max_y(g) -> float:
    if not g:
        return 0.0
    out = 0.0
    for i in range(g.GetN()):
        _, y = graph_point(g, i)
        out = max(out, y + g.GetErrorYhigh(i))
    return out


def graph_min_positive_y(g) -> float:
    if not g:
        return 0.0
    out = 1.0e100
    for i in range(g.GetN()):
        _, y = graph_point(g, i)
        if 0.0 < y < out:
            out = y
    return out if out < 1.0e99 else 0.0


def draw_manual_y_axis_title(ROOT, title: str, x_ndc: float, y_ndc: float, text_size: float) -> None:
    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextFont(42)
    latex.SetTextSize(text_size)
    #latex.SetTextAlign(22)
    latex.SetTextAlign(12)
    latex.SetTextAngle(90.0)
    latex.DrawLatex(x_ndc, y_ndc, title)


def draw_cms_labels(ROOT, cfg: Config, lumi_pb: float) -> None:
    latex = ROOT.TLatex()
    latex.SetNDC(True)
    latex.SetTextAngle(0)
    latex.SetTextColor(ROOT.kBlack)

    latex.SetTextFont(61)
    latex.SetTextSize(0.055)
    latex.DrawLatex(0.145, 0.925, "CMS")

    latex.SetTextFont(52)
    latex.SetTextSize(0.040)
    latex.DrawLatex(0.240, 0.925, cfg.cms_label)

    latex.SetTextFont(42)
    latex.SetTextSize(0.040)
    latex.SetTextAlign(31)
    label = f"{lumi_pb / 1000.0:.3f} fb^{{-1}} (13 TeV)" if cfg.data_period else lumi_label(cfg.era, lumi_pb)
    latex.DrawLatex(0.95, 0.925, label)

    latex.SetTextAlign(13)
    latex.SetTextSize(0.040)
    jet_text = "b-jet" if cfg.jet_mode == "bjet" else "light-jet"
    sign_text = canonical_dilepton_sign(cfg.dilepton_sign)
    era_text = f"{cfg.era}, SingleMuon {cfg.data_period}" if cfg.data_period else cfg.era
    latex.DrawLatex(0.155, 0.85, f"{era_text}, {sign_text}, {jet_text}")
    if cfg.data_period and (not use_qcd_mc(cfg) or not use_dy_mc(cfg)):
        latex.SetTextSize(0.030)
        latex.DrawLatex(0.155, 0.805, "DD: full-era estimate scaled by luminosity")


def print_warnings(cfg: Config, norm: str, warnings: Sequence[str]) -> None:
    if not cfg.verbose_warnings or not warnings:
        return
    print(f"[WARN] {cfg.era} {norm}: {len(warnings)} warning(s)", file=sys.stderr)
    nprint = min(len(warnings), 30)
    for msg in warnings[:nprint]:
        print(f"  - {msg}", file=sys.stderr)
    if len(warnings) > nprint:
        print(f"  - ... {len(warnings) - nprint} more", file=sys.stderr)



def sanitise_hist_for_log_draw(h) -> None:
    """Clip non-finite or negative draw-only bin contents before log-y painting."""
    if not h:
        return
    for ib in range(1, h.GetNbinsX() + 1):
        y = h.GetBinContent(ib)
        if (not math.isfinite(y)) or y < 0.0:
            h.SetBinContent(ib, 0.0)
            h.SetBinError(ib, 0.0)


def build_manual_stack_hists(ROOT, cfg: Config, bkg: Dict[str, object]) -> List[Tuple[str, object]]:
    """Return cumulative histograms that reproduce THStack without using THStack.

    THStack::BuildAndPaint segfaults in some ROOT 6.32/CMSSW 15 PyROOT setups when
    saving this canvas.  A manual stack is robust: for processes ordered bottom to
    top, make cumulative histograms and draw them in reverse order.  The last drawn
    histogram covers only the lower part, leaving the upper bands from the earlier
    cumulative histograms visible.
    """
    cumulative: List[Tuple[str, object]] = []
    running = None
    for proc in stack_draw_order(cfg):
        source = bkg.get(proc)
        if not source:
            continue
        if running is None:
            hcum = source.Clone(_NAMES.unique(f"manual_stack_{proc}"))
        else:
            hcum = running.Clone(_NAMES.unique(f"manual_stack_{proc}"))
            hcum.Add(source)
        hcum.SetDirectory(0)
        hcum.SetStats(False)
        style_bkg_hist(ROOT, hcum, proc)
        if cfg.logy:
            sanitise_hist_for_log_draw(hcum)
        cumulative.append((proc, hcum))
        running = hcum
    return cumulative

def make_asimov_stat_graph(ROOT, cfg, norm, lumi_pb, bkg_total, *, denominator=None):
    """Expected Poisson counting precision, not MC Sumw2 or fit uncertainty.

    Undo display scaling before sqrt(N); Asimov counts are deterministic and
    need not be integers. With a denominator, show after/before and divide only
    the numerator Poisson error by the fixed reference; this is not MC ratio
    error propagation. Non-positive numerator/denominator bins are omitted.
    """
    scale = plot_scale(cfg, norm, lumi_pb)
    per_width = cfg.divide_by_bin_width and variable_spec(cfg).divide_by_bin_width
    graph = ROOT.TGraphAsymmErrors()
    graph.SetName(_NAMES.unique("asimov_poisson_ratio" if denominator is not None else "asimov_poisson"))
    for ib in range(1, bkg_total.GetNbinsX() + 1):
        width = bkg_total.GetXaxis().GetBinWidth(ib)
        unit_scale = scale / width if per_width else scale
        y = float(bkg_total.GetBinContent(ib))
        if unit_scale <= 0.0 or not math.isfinite(y) or y <= 0.0:
            continue
        count = y / unit_scale
        den = float(denominator.GetBinContent(ib)) if denominator is not None else 1.0
        if not math.isfinite(den) or den <= 0.0:
            continue
        error = math.sqrt(count) * unit_scale / den
        ip = graph.GetN()
        graph.SetPoint(ip, bkg_total.GetXaxis().GetBinCenter(ib), y / den)
        graph.SetPointError(ip, width / 2.0, width / 2.0, error, error)
    graph.SetFillStyle(0)
    graph.SetMarkerStyle(26)  # Open upward triangle.
    graph.SetMarkerSize(0.7)
    graph.SetMarkerColor(ROOT.kBlue + 1)
    graph.SetLineColor(ROOT.kBlue + 1)
    graph.SetLineStyle(1)
    graph.SetLineWidth(1)
    return graph


def draw_one_plot(ROOT, cfg: Config, norm: str, edges: Sequence[float], *, comparison_builder=None) -> str:
    inputs = build_plot_inputs(ROOT, cfg, norm, edges)
    comparison_total = comparison_builder(ROOT, cfg, norm, edges, inputs) if comparison_builder else None
    asimov_stat = make_asimov_stat_graph(ROOT, cfg, norm, inputs.lumi_pb, comparison_total) if comparison_total is not None else None
    nominal_asimov = None
    if (comparison_total is not None and is_mass_variable(cfg)
            and not (cfg.blind and cfg.blind_point_mode == "asimov")):
        nominal_asimov = make_asimov_stat_graph(ROOT, cfg, norm, inputs.lumi_pb, inputs.bkg_total)
        nominal_asimov.SetMarkerStyle(24)
        nominal_asimov.SetMarkerColor(ROOT.kBlack)
        nominal_asimov.SetLineColor(ROOT.kBlack)
    if comparison_total is not None:
        ROOT.gStyle.SetEndErrorSize(3)
        comparison_total.SetFillStyle(0)
        comparison_total.SetLineColor(ROOT.kBlue + 1)
        comparison_total.SetLineStyle(1)
        comparison_total.SetLineWidth(3)

    for proc in BKG_PROCESSES:
        style_bkg_hist(ROOT, inputs.bkg[proc], proc)
    manual_stack_hists = build_manual_stack_hists(ROOT, cfg, inputs.bkg)

    g_total = make_unc_graph(ROOT, inputs.bkg_total, inputs.total, "bkg_total_unc") if cfg.draw_systematics else None
    g_stat = make_unc_graph(ROOT, inputs.bkg_total, inputs.stat, "bkg_stat_unc")
    g_stat_outline = make_band_outline_graph(ROOT, inputs.bkg_total, inputs.stat, "bkg_stat_unc_outline", ratio=False)
    style_unc_graph(ROOT, g_total, "total")
    style_unc_graph(ROOT, g_stat, "stat")
    style_band_outline(ROOT, g_stat_outline)

    data_graph = make_data_graph(ROOT, cfg, norm, inputs.lumi_pb, inputs.data, inputs.bkg_total)
    style_data_graph(ROOT, data_graph, cfg)

    colors = signal_colors(ROOT)
    for idx, (mass, h) in enumerate(inputs.signals):
        color = colors[idx % len(colors)]
        style_signal_hist(h, color, idx)

    use_ratio = cfg.draw_ratio and (data_graph is not None or comparison_total is not None)
    canvas = ROOT.TCanvas(_NAMES.unique("c"), "", 900, 850 if use_ratio else 760)

    if use_ratio:
        pad1 = ROOT.TPad(_NAMES.unique("pad1"), "", 0.0, 0.30, 1.0, 1.0)
        pad2 = ROOT.TPad(_NAMES.unique("pad2"), "", 0.0, 0.00, 1.0, 0.30)
        pad1.SetLeftMargin(cfg.left_margin)
        pad1.SetRightMargin(cfg.right_margin)
        pad1.SetTopMargin(cfg.main_top_margin)
        pad1.SetBottomMargin(cfg.main_bottom_margin)
        pad2.SetLeftMargin(cfg.left_margin)
        pad2.SetRightMargin(cfg.right_margin)
        pad2.SetTopMargin(cfg.ratio_top_margin)
        pad2.SetBottomMargin(cfg.ratio_bottom_margin)
        pad1.Draw()
        pad2.Draw()
        pad1.cd()
    else:
        pad1 = canvas
        pad2 = None
        canvas.SetLeftMargin(cfg.left_margin)
        canvas.SetRightMargin(cfg.right_margin)
        canvas.SetTopMargin(cfg.main_top_margin)
        canvas.SetBottomMargin(cfg.no_ratio_bottom_margin)

    if cfg.logy:
        pad1.SetLogy(True)

    # Compute and fix the upper-panel axis range before drawing any object.
    #
    # In earlier versions the range was set through THStack.  Drawing an explicit
    # empty frame first makes --ymin and --ymax literal axis limits, independent
    # of ROOT histogram autoscaling.
    ymax = hist_max_with_error(inputs.bkg_total, inputs.total if cfg.draw_systematics else inputs.stat)
    ymax = max(ymax, graph_max_y(data_graph), graph_max_y(nominal_asimov))
    if asimov_stat is not None:
        ymax = max(ymax, graph_max_y(asimov_stat))
    if comparison_total is not None:
        ymax = max(ymax, hist_max_with_error(comparison_total))
    for _, sig in inputs.signals:
        ymax = max(ymax, hist_max_with_error(sig))
    if ymax <= 0.0:
        ymax = 1.0

    if cfg.logy:
        positives = [hist_min_positive(inputs.bkg_total), graph_min_positive_y(data_graph)]
        positives.extend(hist_min_positive(sig) for _, sig in inputs.signals)
        ymin_auto = min([v for v in positives if v > 0.0], default=1.0e-5)
        y_min_plot = cfg.ymin if cfg.ymin is not None and cfg.ymin > 0.0 else max(1.0e-12, 0.5 * ymin_auto)
        y_max_plot = cfg.ymax if cfg.ymax is not None and cfg.ymax > 0.0 else ymax * 80.0

        # A single --ymin is applied to every requested normalisation.  A value
        # suitable for event yields can be too high after luminosity scaling, so
        # keep the log-frame maximum larger than the requested minimum.
        if y_max_plot <= y_min_plot:
            if cfg.ymax is not None:
                raise ValueError(
                    f"Invalid y-axis range for {norm}: ymin={y_min_plot:g}, "
                    f"ymax={y_max_plot:g}.  Use --ymax larger than --ymin, "
                    "or restrict --normalisations."
                )
            y_max_plot = y_min_plot * 10.0
            inputs.warnings.append(
                f"Auto ymax for {norm} was below --ymin ({y_min_plot:g}); "
                f"raised ymax to {y_max_plot:g} to keep a valid log-axis range.  "
                "For this normalisation, consider using --ymin auto or "
                "--normalisations events."
            )
    else:
        y_min_plot = cfg.ymin if cfg.ymin is not None and cfg.ymin >= 0.0 else 0.0
        y_max_plot = cfg.ymax if cfg.ymax is not None and cfg.ymax > 0.0 else ymax * 1.55
        if y_max_plot <= y_min_plot:
            if cfg.ymax is not None:
                raise ValueError(
                    f"Invalid y-axis range for {norm}: ymin={y_min_plot:g}, "
                    f"ymax={y_max_plot:g}."
                )
            y_max_plot = y_min_plot + max(1.0, abs(y_min_plot) * 0.10)
            inputs.warnings.append(
                f"Auto ymax for {norm} was not above --ymin ({y_min_plot:g}); "
                f"raised ymax to {y_max_plot:g}."
            )

    main_frame = ROOT.TH1D(
        _NAMES.unique("main_frame"),
        "",
        len(edges) - 1,
        array("d", [float(x) for x in edges]),
    )
    main_frame.SetDirectory(0)
    main_frame.SetStats(False)
    main_frame.SetMinimum(y_min_plot)
    main_frame.SetMaximum(y_max_plot)
    main_frame.GetXaxis().SetRangeUser(float(edges[0]), float(edges[-1]))
    main_frame.GetXaxis().SetTitle(variable_spec(cfg).x_title)
    main_frame.GetYaxis().SetTitle("")
    main_frame.GetYaxis().SetLabelSize(0.045)
    if use_ratio:
        main_frame.GetXaxis().SetLabelSize(0.0)
        main_frame.GetXaxis().SetTitleSize(0.0)
    main_frame.Draw("AXIS")

    # Draw the stacked backgrounds manually, avoiding THStack entirely.
    for _, h_stack in reversed(manual_stack_hists):
        h_stack.Draw("hist same")

    if g_total:
        g_total.Draw("E2 same")
    g_stat.Draw("E2 same")
    if g_stat_outline:
        g_stat_outline.Draw("L same")

    if comparison_total is not None:
        asimov_stat.Draw("PX same")  # X suppresses both horizontal and vertical errors.
    if nominal_asimov is not None:
        nominal_asimov.Draw("P same")

    for _, sig in inputs.signals:
        sig.Draw("hist same")
    if data_graph:
        data_graph.Draw("P same" if comparison_total is not None and cfg.blind and cfg.blind_point_mode == "asimov" else "PZ same")

    # Re-draw the explicit frame axes so that the displayed limits remain those
    # requested by --ymin/--ymax after all same-pad objects have been drawn.
    main_frame.Draw("AXIS SAME")

    labels = process_label(cfg)
    if use_qcd_mc(cfg) and cfg.qcd_normalise:
        labels["QCD"] = f"QCD (x {inputs.qcd_normalisation_factor:.3g})"

    leg = ROOT.TLegend(0.56, 0.45 if comparison_total is not None else 0.53, 0.93, 0.86)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextFont(42)
    leg.SetTextSize(0.040)
    if comparison_total is not None:
        leg.SetTextSize(0.034)

    if data_graph:
        if cfg.blind and cfg.blind_point_mode == "asimov":
            leg.AddEntry(data_graph, "Bkg: no top-p_{T} reweight (Poisson stat.)" if comparison_total is not None else "Bkg Asimov", "pe")
        elif cfg.blind and cfg.blind_point_mode == "toy":
            leg.AddEntry(data_graph, "Bkg toy", "pe")
        else:
            leg.AddEntry(data_graph, "Data", "pe")

    for proc in legend_bkg_order(cfg):
        leg.AddEntry(inputs.bkg[proc], labels[proc], "f")
    if comparison_total is not None:
        leg.AddEntry(asimov_stat, "Bkg: with top-p_{T} reweight", "p")
        if nominal_asimov is not None:
            leg.AddEntry(nominal_asimov, "Bkg: no top-p_{T} reweight (Poisson stat.)", "pe")
    elif cfg.top_pt_reweight:
        leg.AddEntry(inputs.bkg["tt"], "Top-p_{T} reweighted", "")

    if g_total:
        leg.AddEntry(g_total, "Bkg stat #oplus syst unc.", "f")
    leg.AddEntry(g_stat, "Bkg stat unc.", "f")

    for mass, sig in inputs.signals:
        scale_label = signal_scale_label(cfg)
        label = f"Z' (m={mass_label(mass).replace('p', '.')} GeV"
        if scale_label:
            label += f", {scale_label}"
        label += ")"
        leg.AddEntry(sig, label, "l")
    leg.Draw()

    draw_cms_labels(ROOT, cfg, inputs.lumi_pb)
    draw_manual_y_axis_title(ROOT, y_axis_title(cfg, norm), cfg.y_axis_title_ndc_x, 0.65, cfg.main_y_axis_title_size)

    if cfg.blind:
        note = ROOT.TLatex()
        note.SetNDC(True)
        note.SetTextFont(42)
        note.SetTextSize(0.040)
        if cfg.blind_point_mode == "data" and is_mass_variable(cfg):
            note.DrawLatex(0.155, 0.78, f"Data blinded for {cfg.blind_low:g} < m_{{#mu^{{+}}#mu^{{-}}}} < {cfg.blind_high:g} GeV")
        elif cfg.blind_point_mode == "asimov":
            note.DrawLatex(0.155, 0.78, "Blind: background-only Asimov points")
        elif cfg.blind_point_mode == "toy":
            note.DrawLatex(0.155, 0.78, "Blind: background-only toy points")

    pad1.RedrawAxis()

    if use_ratio and pad2 is not None:
        pad2.cd()
        ratio = make_ratio_graph(ROOT, data_graph, inputs.bkg_total)
        ratio_total = make_ratio_unc_graph(ROOT, inputs.bkg_total, inputs.total, "ratio_total_unc") if cfg.draw_systematics else None
        ratio_stat = make_ratio_unc_graph(ROOT, inputs.bkg_total, inputs.stat, "ratio_stat_unc")
        ratio_stat_outline = make_band_outline_graph(ROOT, inputs.bkg_total, inputs.stat, "ratio_stat_unc_outline", ratio=True)
        style_unc_graph(ROOT, ratio_total, "total")
        style_unc_graph(ROOT, ratio_stat, "stat")
        style_band_outline(ROOT, ratio_stat_outline)
        style_data_graph(ROOT, ratio, cfg)

        frame = inputs.bkg_total.Clone(_NAMES.unique("ratio_frame"))
        frame.Reset("ICESM")
        frame.SetMinimum(cfg.ratio_min)
        frame.SetMaximum(cfg.ratio_max)
        frame.GetXaxis().SetRangeUser(float(edges[0]), float(edges[-1]))
        frame.GetXaxis().SetTitle(variable_spec(cfg).x_title)
        frame.GetYaxis().SetTitle("")
        frame.GetXaxis().SetTitleSize(0.12)
        frame.GetXaxis().SetLabelSize(0.1)
        frame.GetYaxis().SetTitleSize(0.12)
        frame.GetYaxis().SetLabelSize(0.1)
        frame.GetYaxis().SetNdivisions(505)
        frame.Draw("axis")
        ratio_title = "Ratio" if comparison_total is not None else "Data / Bkg"
        draw_manual_y_axis_title(ROOT, ratio_title, cfg.y_axis_title_ndc_x, 0.5,
                                 cfg.ratio_y_axis_title_size)

        if ratio_total:
            ratio_total.Draw("E2 same")
        ratio_stat.Draw("E2 same")
        if ratio_stat_outline:
            ratio_stat_outline.Draw("L same")
        line = ROOT.TLine(float(edges[0]), 1.0, float(edges[-1]), 1.0)
        line.SetLineColor(ROOT.kBlack)
        line.SetLineStyle(2)
        line.SetLineWidth(1)
        line.Draw("same")
        if comparison_total is not None:
            prediction_ratio = make_asimov_stat_graph(
                ROOT, cfg, norm, inputs.lumi_pb, comparison_total,
                denominator=inputs.bkg_total)
            prediction_ratio.Draw("PX same")
            nominal_asimov_ratio = make_ratio_graph(ROOT, nominal_asimov, inputs.bkg_total)
            if nominal_asimov_ratio is not None:
                nominal_asimov_ratio.SetMarkerStyle(24)
                nominal_asimov_ratio.SetMarkerSize(0.7)
                nominal_asimov_ratio.SetMarkerColor(ROOT.kBlack)
                nominal_asimov_ratio.SetLineColor(ROOT.kBlack)
                nominal_asimov_ratio.Draw("P same")
            ratio_legend = ROOT.TLegend(0.17, 0.70 if nominal_asimov is not None else 0.80, 0.94, 0.96)
            ratio_legend.SetNColumns(2)
            ratio_legend.SetBorderSize(0)
            ratio_legend.SetFillStyle(0)
            ratio_legend.SetTextSize(0.055)
            if ratio:
                point_label = "Asimov" if cfg.blind and cfg.blind_point_mode == "asimov" else "Toy" if cfg.blind and cfg.blind_point_mode == "toy" else "Data"
                ratio_legend.AddEntry(ratio, point_label + " / Before", "pe")
            ratio_legend.AddEntry(prediction_ratio, "After / Before", "p")
            if nominal_asimov_ratio is not None:
                ratio_legend.AddEntry(nominal_asimov_ratio, "Nominal Asimov / Before", "pe")
            ratio_legend.Draw()
        if ratio:
            ratio.Draw("P same" if comparison_total is not None and cfg.blind and cfg.blind_point_mode == "asimov" else "PZ same")
        pad2.RedrawAxis()

    os.makedirs(cfg.output_dir, exist_ok=True)

    if not cfg.blind:
        data_tag = "unblind"
    elif cfg.blind_point_mode == "asimov":
        data_tag = "asimov"
    elif cfg.blind_point_mode == "toy":
        data_tag = "toy"
    else:
        data_tag = "blind"

    qcd_tag = "_QCDMC" if use_qcd_mc(cfg) else "_QCDDD"
    if use_qcd_mc(cfg):
        qcd_tag += "_norm" if cfg.qcd_normalise else "_raw"
    dy_tag = "_DYMC" if use_dy_mc(cfg) else "_DYDD"
    syst_tag = "" if cfg.draw_systematics else "_statOnly"
    jet_tag = "_LightJet" if cfg.jet_mode == "lightjet" else "_BJet"
    sign_tag = "_SS" if canonical_dilepton_sign(cfg.dilepton_sign) == "SS" else ""
    rebin_tag = f"_rebin{cfg.rebin_factor}" if cfg.rebin_factor > 1 else ""
    x_range_tag = ""
    spec = variable_spec(cfg)
    plot_xmin = spec.xmin if cfg.xmin is None else cfg.xmin
    plot_xmax = spec.xmax if cfg.xmax is None else cfg.xmax
    if not cfg.bin_edges and (abs(plot_xmin - spec.xmin) > 1.0e-9 or abs(plot_xmax - spec.xmax) > 1.0e-9):
        x_range_tag = f"_x{mass_label(plot_xmin)}to{mass_label(plot_xmax)}"

    out_base = os.path.join(
        cfg.output_dir,
        f"{plot_era_tag(cfg)}_{spec.key}_{norm}_{data_tag}{jet_tag}{sign_tag}{qcd_tag}{dy_tag}{syst_tag}{rebin_tag}{x_range_tag}",
    )
    if cfg.dy_shape_model == 'linear':
        out_base += '_DYlinearShape_lnN'+mass_label(cfg.dy_norm_prior)
    if comparison_total is not None:
        out_base += "_TopPtComparison"
    elif cfg.top_pt_reweight:
        out_base += "_TopPtReweight"
    if cfg.tt_norm != 1.0:
        out_base += f"_TTNorm{str(cfg.tt_norm).replace('.', 'p')}"
    for ext in cfg.extensions:
        canvas.SaveAs(f"{out_base}.{ext}")

    if cfg.save_root:
        fout = ROOT.TFile.Open(f"{out_base}.root", "RECREATE")
        for proc, hist in inputs.bkg.items():
            hist.Write(proc)
        inputs.bkg_total.Write("bkg_total")
        if inputs.data and comparison_total is None:
            inputs.data.Write("data")
        if comparison_total is not None:
            comparison_total.Write("bkg_toppt_reweighted")
            asimov_stat.Write("asimov_poisson_stat")
            if nominal_asimov is not None:
                nominal_asimov.Write("nominal_asimov_poisson_stat")
            if data_graph:
                data_graph.Write("displayed_data")
            if use_ratio:
                prediction_ratio.Write("bkg_toppt_over_nominal")
                prediction_ratio.Write("asimov_poisson_stat_ratio")
                if nominal_asimov_ratio is not None:
                    nominal_asimov_ratio.Write("nominal_asimov_poisson_stat_ratio")
        for mass, sig in inputs.signals:
            sig.Write(f"sig_M{mass_label(mass)}")
        g_stat.Write("bkg_stat_unc")
        if g_total:
            g_total.Write("bkg_stat_plus_syst_unc")
        fout.Close()

    print_warnings(cfg, norm, inputs.warnings)
    return out_base


def variables_for_request(cfg: Config) -> List[str]:
    requested = canonical_variable(cfg.variable)
    if requested != "all":
        return [requested]
    keys = list(VARIABLE_SPECS)
    if cfg.jet_mode == "lightjet":
        keys = [key for key in keys if not key.startswith("jet1_")]
    return keys


def apply_variable_blinding_mode(cfg: Config) -> Config:
    """Apply the requested blinding policy variable by variable.

    With --blind:
      * dimuon_mass keeps the ordinary mass-window blinding and therefore uses
        real data only outside the blinded mass interval;
      * every other validation variable is automatically converted to a
        background-only Asimov plot, because the one-dimensional object
        histogram does not retain m_mumu and cannot be mass-window blinded
        afterwards.

    Explicit --data-mode blind_asimov/blind_toy and --unblind are preserved.
    """
    if is_mass_variable(cfg):
        return cfg

    if cfg.blind and cfg.blind_point_mode == "data":
        print(
            f"[INFO] {cfg.variable}: --blind requested; using background-only "
            "Asimov points for this non-mass validation variable."
        )
        return replace(cfg, blind=True, blind_point_mode="asimov")

    return cfg


def run(cfg: Config, *, comparison_builder=None) -> List[str]:
    validate_data_period(cfg)
    ROOT = import_root()
    ROOT.gROOT.SetBatch(True)
    set_readable_cms_style(ROOT)

    cfg.era = canonical_era(cfg.era)
    cfg.jet_mode = canonical_jet_mode(cfg.jet_mode)
    cfg.dilepton_sign = canonical_dilepton_sign(cfg.dilepton_sign)
    cfg.qcd_method = canonical_background_method(cfg.qcd_method, option_name="qcd-method")
    cfg.dy_method = canonical_background_method(cfg.dy_method, option_name="dy-method")
    cfg.uncertainty, cfg.draw_systematics = canonical_uncertainty(cfg.uncertainty)
    years_for_era(cfg.era)
    if cfg.data_period:
        source = POSTVFP_LUMI_SOURCE if cfg.period_lumi_fb is None else "--period-lumi-fb"
        mc_lumi = POSTVFP_MC_LUMI_FB if cfg.mc_lumi_fb is None else cfg.mc_lumi_fb
        print(f"[period] {cfg.era} SingleMuon {cfg.data_period}: "
              f"data=Skim_NIsoMuon_SingleMuon_{cfg.data_period}.root; "
              f"lumi={selected_period_lumi_fb(cfg):.9g} fb^-1; MC lumi={mc_lumi:.12g} fb^-1; "
              f"prediction scale={period_prediction_scale(cfg, cfg.era):.9g}; source={source}")

    if cfg.draw_systematics and (cfg.jet_mode != "bjet" or cfg.dilepton_sign != "OS"):
        raise ValueError(
            "The current RunSyst/RunXSecSyst production contains only OS BJet histograms. "
            "Use --uncertainty stat-only for BJet-SS or LightJet control-region plots."
        )

    outputs: List[str] = []
    requested_variables = variables_for_request(cfg)
    for variable in requested_variables:
        this_cfg = replace(cfg, variable=variable)
        this_cfg = apply_variable_blinding_mode(this_cfg)
        if not is_mass_variable(this_cfg):
            print(
                f"[INFO] {variable}: validation distribution uses QCD MC and DY MC; "
                "the data-driven QCD/DY estimators are mass-template methods."
            )
            if this_cfg.qcd_normalise:
                print("[INFO] QCD MC single-value normalisation is enabled.")
        edges = make_bin_edges(this_cfg)
        for norm in this_cfg.normalisations:
            norm_key = norm.lower().strip()
            if norm_key not in {"events", "xsec"}:
                raise ValueError(f"Unknown normalisation: {norm}. Use events or xsec.")
            print(f"[INFO] Drawing {variable}, normalisation: {norm_key}")
            outputs.append(draw_one_plot(ROOT, this_cfg, norm_key, edges, comparison_builder=comparison_builder))

    print("[DONE] wrote:")
    for out in outputs:
        for ext in cfg.extensions:
            print(f"  {out}.{ext}")
        if cfg.save_root:
            print(f"  {out}.root")
    return outputs


def make_parser() -> argparse.ArgumentParser:
    examples = r"""
Examples:
  # Default: unblinded, stat-only. Object-validation variables use QCD MC
  # with one (Data - non-QCD MC)/QCD MC normalisation factor.
  python3 plotter.py --era Run2

  # All Run-3 object-validation plots
  python3 plotter.py --era Run3 --variable all

  # With --blind, dimuon mass uses mass-window blinding and all other\n  # validation variables automatically use background-only Asimov points.\n  python3 plotter.py --era Run2 --variable all --blind

  # Draw stat+syst and require every applicable systematic template
  python3 plotter.py --era Run2 --uncertainty syst+stat --strict

  # Disable the default QCD MC normalisation
  python3 plotter.py --era Run3 --variable all --no-qcd-normalise

  # Explicitly draw signal.  Without --signal-scale or --draw-signal, no signal is drawn.
  python3 plotter.py --era Run2 --signal-scale 1000

  # Same-sign light-jet region using the new aliases
  python3 plotter.py --era 2018 --dimuon-sign SS --jet-flavour light-jet

Systematic treatment:
  * --uncertainty stat-only (default) never opens RunSyst/ or RunXSecSyst/
  * --uncertainty syst+stat follows the final limit_workflow.py nuisance model
  * data-driven QCD: QCD_norm + absolute QCD_shape + QCD_stat from QCDStat/metadata
  * QCD_stat integrates fitted bins before propagation; common transport uses
    era-local low-NF+fit bounds plus an MC component correlated within each Run
    (legacy methods retain independent full NF+fit bounds)
  * data-driven DY: constant aMC NF + NFStat/NFModel from DYAux + LightJetStat;
    no NF-mode DY RunSyst templates or extra DY_stat
  * PU/muon ID/muon scale share a source within Run2 or Run3
  * JES/JER/muon trigger and BTV-uncorrelated sources are independent by era
  * L1 prefiring is era-specific for 2016pre/postVFP, 2017, and 2018
  * BTV correlated sources are shared within Run2 and within Run3
  * generator theory is tt/ST only: symmetric-Hessian PDF, shared alphaS,
    and separate process-specific muF/muR nuisances; no 7-point scale envelope
  * generic tt_xsec and ST_xsec nuisances are disabled; tt_mass is retained
  * luminosity uses the same Lumi POG multiyear Cholesky components as Combine
  * fitted QCD reads the producer's stored transfer method (default: era-local
    R_data(low) times a common Run2/Run3 MC double ratio at 11--80 GeV);
    no second normalisation is applied
  * blinded QCD-MC mass validation uses native 5--9 GeV normalisation bins,
    independent of the display range and rebinning
  * signal is drawn nominal-only; signal RunXSecSyst is not produced

No-argument behaviour:
  Running `python3 plotter.py` prints this instruction and exits.
"""
    parser = argparse.ArgumentParser(
        prog="plotter.py",
        description=(
            "Draw NIsoMuon mass and object-validation distributions using PyROOT, with explicit "
            "per-process systematic checks and Run-2/Run-3 correlation propagation."
        ),
        epilog=examples,
        formatter_class=argparse.RawTextHelpFormatter,
    )

    parser.add_argument("--era", choices=list(ERA_GROUPS.keys()), required=True)
    parser.add_argument("--data-period", choices=tuple(POSTVFP_DATA_LUMI_FB),
                        help="2016postVFP SingleMuon F/G/H comparison; full-era predictions scaled by period luminosity")
    parser.add_argument("--period-lumi-fb", type=float, default=None,
                        help="override certified period luminosity [fb^-1]; requires --data-period")
    parser.add_argument("--mc-lumi-fb", type=float, default=None,
                        help="override full-era luminosity already applied to MC [fb^-1]; requires --data-period")
    parser.add_argument("--variable", default="dimuon_mass", help="dimuon_mass, jet0/1_{pt,eta,phi}, mu_lead/sub_{pt,eta,phi}, or all")
    parser.add_argument("--data-mode", default="unblind", help="blind, blind_asimov, blind_toy, or unblind; default: unblind")
    parser.add_argument("--blind", dest="data_mode", action="store_const", const="blind", help="alias for --data-mode blind")
    parser.add_argument("--unblind", dest="data_mode", action="store_const", const="unblind", help="alias for --data-mode unblind")

    parser.add_argument("--qcd-method", default="data-driven", help="data-driven or mc; non-mass validation variables always use QCD MC")
    parser.add_argument("--qcd-normalise", "--qcd-normalize", dest="qcd_normalise", action="store_true",
                        help="normalise QCD MC by one (Data - non-QCD MC)/QCD MC factor; default")
    parser.add_argument("--no-qcd-normalise", "--no-qcd-normalize", dest="qcd_normalise", action="store_false",
                        help="do not apply the single-value QCD MC normalisation")
    parser.set_defaults(qcd_normalise=True)
    parser.add_argument("--qcd-normalisation-diagnostics", "--qcd-normalization-diagnostics",
                        action="store_true", dest="qcd_normalisation_diagnostics",
                        help="BJet OS dimuon_mass: print SS-fit/MC/OS closure and save native-yield JSON; no refit or rescale")

    parser.add_argument("--dy-method", default="data-driven", help="mc or data-driven; default: data-driven")
    parser.add_argument("--uncertainty", default="stat-only", help="stat-only or syst+stat; default: stat-only")
    parser.add_argument("--stat-only", dest="uncertainty", action="store_const", const="stat-only",
                        help="alias for --uncertainty stat-only")
    parser.add_argument("--stat-syst", "--syst-stat", dest="uncertainty", action="store_const", const="syst+stat",
                        help="alias for --uncertainty syst+stat")

    parser.add_argument("--jet-mode", "--jet-flavour", "--jet-flavor", dest="jet_mode", default="bjet",
                        help="bjet/b-jet or lightjet/light-jet; default: bjet")
    parser.add_argument("--dilepton-sign", "--dimuon-sign", "--sign", dest="dilepton_sign", default="OS",
                        help="OS/opposite-sign or SS/same-sign; default: OS")
    parser.add_argument("--ss", "--same-sign", dest="dilepton_sign", action="store_const", const="SS", help="alias for --dilepton-sign SS")
    parser.add_argument("--os", "--opposite-sign", dest="dilepton_sign", action="store_const", const="OS", help="alias for --dilepton-sign OS")
    parser.add_argument("--b-jet", dest="jet_mode", action="store_const", const="bjet", help="alias for --jet-flavour b-jet")
    parser.add_argument("--light-jet", dest="jet_mode", action="store_const", const="lightjet", help="alias for --jet-flavour light-jet")

    parser.add_argument("--xmin", type=float, default=None, help="override variable-specific default xmin")
    parser.add_argument("--xmax", type=float, default=None, help="override variable-specific default xmax")
    parser.add_argument("--ymin", type=parse_optional_float, default=0.5, help="number or auto; default: 10")
    parser.add_argument("--ymax", type=parse_optional_float, default=None, help="number or auto; default: auto")
    parser.add_argument("--bin-width", type=float, default=None, help="override variable-specific default bin width")
    parser.add_argument("--rebin-factor", "--rebin", dest="rebin_factor", type=int, default=1, help="merge this many neighbouring plotting bins; default: 1")
    parser.add_argument("--bin-edges", type=parse_float_list, default=None, help="comma/space separated edges; overrides xmin/xmax/bin-width before rebinning")

    parser.add_argument("--signal-scale", type=float, default=None,
                        help="draw signal with this extra multiplicative scale; if omitted, signal is not drawn")
    parser.add_argument("--draw-signal", action="store_true",
                        help="draw signal with scale 1 unless --signal-scale is also given")
    parser.add_argument("--signal-masses", type=parse_float_list, default=parse_float_list("20,50"), help="comma/space separated mass list; default: 20,50")
    parser.add_argument("--signal-reference-xsec-pb", type=float, default=1.0)
    parser.add_argument("--signal-xsec-pb", type=float, default=-1.0)

    parser.add_argument("--normalisations", type=parse_str_list, default=parse_str_list("events"), help="comma/space separated list among events,xsec; default: events")

    parser.add_argument("--base-dir", default="/data6/Users/joonblee/SKOutput/Run2UL_v3_Run3_v13/NIsoMuon")
    parser.add_argument("--trigger", default="", help="legacy optional trigger subdirectory; leave empty for current SKOutput")
    parser.add_argument("--muon-id", default="POGMedium")
    parser.add_argument("--jet-id", default="tight")

    parser.add_argument("--qcd-data-driven-file", default="NIsoMuon_SS_fit.root")
    parser.add_argument("--qcd-mc-file", default="NIsoMuon_QCD_Inclusive.root")
    parser.add_argument('--audit-dy-shape', action='store_true',
                        help='Read-only strict audit of linear DYAux and prefit shape, without other backgrounds or OS data')
    parser.add_argument('--dy-shape-model', choices=('none','linear'), default='none',
                        help='linear: common DY closure prefit shape + in-situ DY prior; requires updated DYAux and OS BJet mass edges 11--80')
    parser.add_argument('--dy-norm-prior', type=float, default=1.5,
                        help='DY lnN kappa in linear-closure plots only (default: 1.5)')
    parser.add_argument("--dy-data-driven-file", default="NIsoMuon_DYJets_est.root")
    parser.add_argument("--dy-mc-file", default="NIsoMuon_DYJets_Inclusive.root")
    parser.add_argument("--tt-file", default="NIsoMuon_tt.root")
    parser.add_argument("--tt-norm", type=float, default=1.0,
                        help="scale ttbar after QCD normalisation (default: 1.0)")
    parser.add_argument("--top-pt-reweight", action="store_true",
                        help="replace only ttbar and its systematic templates from BASE/TopPtReweight; keep nominal QCD normalisation and other backgrounds")
    parser.add_argument("--st-file", default="NIsoMuon_ST.root")
    parser.add_argument("--others-file", default="NIsoMuon_Others.root")

    parser.add_argument("--blind-low", type=float, default=11., help="lower edge of dimuon-mass blind interval; default: 11 GeV")
    parser.add_argument("--blind-high", type=float, default=80.0, help="upper edge of dimuon-mass blind interval; default: 80 GeV")
    parser.add_argument("--blind-visible-data-max", type=float, default=9.0)
    parser.add_argument("--toy-seed", type=int, default=37829)

    parser.add_argument("--output-dir", default="plots")
    parser.add_argument("--extensions", type=parse_str_list, default=parse_str_list("pdf,png"))
    parser.add_argument("--save-root", action="store_true")

    parser.add_argument("--linear", dest="logy", action="store_false", help="use linear y axis instead of log")
    parser.add_argument("--logy", dest="logy", action="store_true", help="use log y axis; default")
    parser.set_defaults(logy=True)
    parser.add_argument("--no-ratio", dest="draw_ratio", action="store_false", help="do not draw the Data/Bkg ratio panel")
    parser.add_argument("--ratio-min", "--ratio-ymin", "--ratio-y-min", dest="ratio_min", type=float, default=0., help="minimum of the Data/Bkg ratio-panel y axis; default: 0.")
    parser.add_argument("--ratio-max", "--ratio-ymax", "--ratio-y-max", dest="ratio_max", type=float, default=2., help="maximum of the Data/Bkg ratio-panel y axis; default: 2.")
    parser.add_argument("--cms-label", default="Preliminary")

    parser.add_argument("--no-bin-width-normalisation", dest="divide_by_bin_width", action="store_false")
    parser.add_argument(
        "--strict",
        action="store_true",
        help=(
            "abort if any nominal input or any required systematic variation is "
            "missing for an applicable process or era"
        ),
    )
    parser.add_argument("--quiet-warnings", dest="verbose_warnings", action="store_false")
    parser.add_argument("--quiet-systematics", dest="verbose_systematics", action="store_false")

    return parser

def config_from_args(args: argparse.Namespace) -> Config:
    blind, blind_point_mode, _ = canonical_data_mode(args.data_mode)
    uncertainty, draw_systematics = canonical_uncertainty(args.uncertainty)
    if args.blind_high <= args.blind_low:
        raise ValueError("blind_high must be larger than blind_low.")
    if args.draw_ratio and args.ratio_max <= args.ratio_min:
        raise ValueError(
            "ratio_max must be larger than ratio_min. "
            "Use --ratio-ymin/--ratio-ymax or --ratio-min/--ratio-max."
        )

    if not math.isfinite(args.dy_norm_prior) or args.dy_norm_prior <= 1.:
        raise ValueError('--dy-norm-prior must exceed one')
    if not math.isfinite(args.tt_norm) or args.tt_norm < 0.0:
        raise ValueError("--tt-norm must be finite and non-negative.")

    cfg = Config(
        base_dir=args.base_dir,
        era=args.era,
        trigger=args.trigger,
        data_period=args.data_period,
        period_lumi_fb=args.period_lumi_fb,
        mc_lumi_fb=args.mc_lumi_fb,
        variable=canonical_variable(args.variable),
        muon_id=args.muon_id,
        jet_id=args.jet_id,
        jet_mode=canonical_jet_mode(args.jet_mode),
        dilepton_sign=canonical_dilepton_sign(args.dilepton_sign),
        blind=blind,
        blind_point_mode=blind_point_mode,
        toy_seed=args.toy_seed,
        blind_low=args.blind_low,
        blind_high=args.blind_high,
        blind_visible_data_max=args.blind_visible_data_max,
        draw_signal=bool(args.draw_signal or args.signal_scale is not None),
        signal_masses=list(args.signal_masses),
        signal_scale=1.0 if args.signal_scale is None else args.signal_scale,
        signal_reference_xsec_pb=args.signal_reference_xsec_pb,
        signal_xsec_pb=args.signal_xsec_pb,
        normalisations=[x.lower() for x in args.normalisations],
        xmin=args.xmin,
        xmax=args.xmax,
        bin_width=args.bin_width,
        rebin_factor=args.rebin_factor,
        bin_edges=list(args.bin_edges) if args.bin_edges else [],
        qcd_method=canonical_background_method(args.qcd_method, option_name="qcd-method"),
        qcd_normalise=bool(args.qcd_normalise),
        qcd_normalisation_diagnostics=args.qcd_normalisation_diagnostics,
        dy_method=canonical_background_method(args.dy_method, option_name="dy-method"),
        dy_shape_model=args.dy_shape_model, dy_norm_prior=args.dy_norm_prior,
        uncertainty=uncertainty,
        draw_systematics=draw_systematics,
        qcd_data_driven_file=args.qcd_data_driven_file,
        qcd_mc_file=args.qcd_mc_file,
        dy_data_driven_file=args.dy_data_driven_file,
        dy_mc_file=args.dy_mc_file,
        tt_file=args.tt_file,
        tt_norm=args.tt_norm,
        top_pt_reweight=args.top_pt_reweight,
        st_file=args.st_file,
        others_file=args.others_file,
        divide_by_bin_width=args.divide_by_bin_width,
        output_dir=args.output_dir,
        extensions=args.extensions,
        save_root=args.save_root,
        logy=args.logy,
        draw_ratio=args.draw_ratio,
        ratio_min=args.ratio_min,
        ratio_max=args.ratio_max,
        ymin=args.ymin,
        ymax=args.ymax,
        cms_label=args.cms_label,
        strict=args.strict,
        verbose_warnings=args.verbose_warnings,
        verbose_systematics=args.verbose_systematics,
    )
    validate_data_period(cfg)
    return cfg

def print_instructions() -> None:
    parser = make_parser()
    parser.print_help()


def normalise_cli_hyphen_typos(argv: Sequence[str]) -> List[str]:
    """Accept accidental long-option prefixes such as ----normalisations.

    The canonical form remains two hyphens.  This only collapses tokens that look
    like long options with three or more leading hyphens; negative numbers are not
    affected.
    """
    out: List[str] = []
    for token in argv:
        if token.startswith("---") and len(token) > 3:
            stripped = token.lstrip("-")
            if stripped:
                out.append("--" + stripped)
                continue
        out.append(token)
    return out


def audit_dy_linear_inputs(cfg):
    """Strict DY-only audit; no signal-region data or other-process inputs read."""
    import ROOT
    import dy_closure_shape as closure
    edges = make_bin_edges(cfg)
    years = years_for_era(cfg.era)
    by_year = {}
    totals = {}
    for year in years:
        filename = os.path.join(root_dir_for_year(cfg,year),cfg.dy_data_driven_file)
        handle = ROOT.TFile.Open(filename)
        if not handle or handle.IsZombie():
            raise ValueError('Missing DY input '+filename)
        try:
            source, weighted, meta = closure.read_inputs(handle)
            scalar = handle.Get(DY_AUX_NF_AMC_PATH)
            if not scalar:
                raise ValueError('Missing DY NF scalar')
            hist = rebin_hist(source,edges);hist.SetDirectory(0)
            hist.Scale(float(scalar.GetBinContent(1))*period_prediction_scale(cfg,year))
        finally:
            handle.Close()
        totals[year] = float(hist.Integral())
        apply_bin_width_normalization(cfg,hist)
        by_year[year] = {'DY':hist}
    summary = []
    n = len(edges)-1
    down2, up2 = [0.]*n, [0.]*n
    dy_linear_uncertainty(ROOT,cfg,years,by_year,edges,1.,down2,up2,summary)
    output = Path(cfg.output_dir)
    output.mkdir(parents=True,exist_ok=True)
    path = output/('DYClosureLinearAudit_'+cfg.era+'.json')
    path.write_text(json.dumps(dict(configuration=closure.configuration(),nominal_signed_totals=totals,
                                   summary=summary,down2=down2,up2=up2),indent=2,allow_nan=False)+'\n')
    print('[DY CLOSURE AUDIT] PASS: '+str(path))


def main(argv: Optional[Sequence[str]] = None) -> int:
    argv = normalise_cli_hyphen_typos(list(sys.argv[1:] if argv is None else argv))
    if not argv:
        print_instructions()
        return 0

    parser = make_parser()
    args = parser.parse_args(argv)
    if args.draw_ratio and args.ratio_max <= args.ratio_min:
        parser.error("ratio-panel ymax must be larger than ymin. Use --ratio-ymin/--ratio-ymax or --ratio-min/--ratio-max.")
    cfg = config_from_args(args)
    if args.audit_dy_shape:
        if cfg.dy_shape_model != 'linear':
            parser.error('--audit-dy-shape requires --dy-shape-model linear')
        audit_dy_linear_inputs(cfg)
    else:
        run(cfg)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())



