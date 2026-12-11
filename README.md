# SKPlotMaker

Analysis-specific PyROOT utilities for the CMS `NIsoMuon` workflow.  The repository contains the post-processing, background-estimation, validation, efficiency, signal-fit, and plotting scripts used for the non-isolated dimuon analysis.

This is **not intended to be a general-purpose plotting package**.  Most defaults intentionally encode the current analysis choices, ROOT histogram naming, input directory layout, blinding convention, and background-estimation strategy.

For coding agents, see [`AGENTS.md`](AGENTS.md) before modifying the analysis code.

## Analysis intent

The analysis targets a narrow dimuon resonance reconstructed inside a jet, with a separate b-tagged event category used for the signal region.  The repository is the final post-processing layer after the analyser has produced ROOT histograms.

The main design is:

1. merge per-sample ROOT outputs into analysis-level process files;
2. derive data-driven DY and QCD background templates;
3. make blinded signal-region and unblinded control/validation plots;
4. validate muon ID and trigger efficiencies;
5. fit signal mass shapes and detector mass resolution.

The analysis logic is deliberately explicit.  Physics choices such as fit ranges, control regions, nuisance-template names, and the nominal data-driven methods should not be changed merely for code simplification.

## DY jet-veto map and signal cutflow summaries

Run `collect_jetveto_cutflow.py` from SKPlotMaker after loading PyROOT.
Point `--base` to the analyser's `NIsoMuon` output directory containing
`JetVetoMapStudy/<era>/` and `Cutflow/<era>/`. Use merged per-sample files
from completed jobs.

```bash
# Run 2 from SKFlatAnalyzer
python3 collect_jetveto_cutflow.py --era Run2 \
  --base "/data6/Users/$USER/SKOutput/${SKFlatOutputV:-Run2UL_v3_Run3_v13}/NIsoMuon" \
  --signal-list "$SKFlat_WD/SampleLists/Run2signal.txt" --out run2_summary

# Run 3 from SKNanoAnalyzer
python3 collect_jetveto_cutflow.py --era Run3 \
  --base "$SKNANO_OUTPUT/NIsoMuon" \
  --signal-list "$SKNANO_HOME/SampleLists/Run3signal.txt" --out run3_summary
```

Use `--study dy` for DY only, which needs no signal list, or
`--study cutflow` for signal only. For a custom DY retry output, add
`--dy-file 2017:DYJets10to50=/path/to/retry/NIsoMuon_DYJets10to50.root`.
The path override is repeatable.

- `dy_veto_summary.csv` reports map-on and map-off yields in 11–80 GeV,
  yields per integrated luminosity, and the SR/CR ratio for the sum of the
  two nominal DY MC slices. Each full Run row sums the era yields before
  taking ratios.
- `dy_veto_mass_bins.csv` reports map-on and map-off yields and ratios per
  1 GeV mass bin. A blank ratio indicates a nonpositive denominator.
- `signal_reco_cutflow.csv` sums generator pT slices per era and mass before
  taking cutflow fractions. The corrected expected yield is reported at
  the final step.
- `signal_fiducial_cutflow.csv` adds the truth cutflow conditional on the
  CMS GEN filter and the reco cutflow conditional on particle-level fiducial
  selection when the input histograms are available, including in Run 2.
  Each uses its own input bin as denominator.
- `inputs.csv` records the exact ROOT file paths read by the script.

To collect and plot selected mass points, pass `--mass` to the collector.
Every listed signal slice of each selected mass must have a merged ROOT file
in each selected era. The PDF plotter uses Matplotlib.

```bash
python3 collect_jetveto_cutflow.py --study cutflow --era Run3 \
  --base "$SKNANO_OUTPUT/NIsoMuon" \
  --signal-list "$SKNANO_HOME/SampleLists/Run3signal.txt" \
  --mass 12 40 70 --out run3_summary &&
python3 plot_signal_cutflow.py run3_summary --mass 12 40 70
```

PDFs are written to `run3_summary/plots/`, one per era and available
cutflow type. Use `--era 2022EE` to select one era or omit `--mass` to
plot all available mass points.

For nominal background MC, run the collector with the same sample list and
analyser environment used for submission:

```bash
python3 collect_jetveto_cutflow.py --study background-cutflow --era Run2 \
  --base "/data6/Users/$USER/SKOutput/Run2UL_v3_Run3_v13/NIsoMuon" \
  --background-list "$SKFlat_WD/SampleLists/Run2mc.txt" --out run2_background_cutflow &&
python3 plot_signal_cutflow.py run2_background_cutflow --background

python3 collect_jetveto_cutflow.py --study background-cutflow --era Run3 \
  --base "$SKNANO_OUTPUT/NIsoMuon" \
  --background-list "$SKNANO_HOME/SampleLists/Run3mc.txt" \
  --sample-data "$SKNANO_DATA" --out run3_background_cutflow &&
python3 plot_signal_cutflow.py run3_background_cutflow --background
```

`background_reco_cutflow.csv` contains sums of generator-normalised weights,
step and cumulative fractions, and the corrected expected event yield at the
final step for each era and process. The PDFs under `plots/` show cumulative
fractions. DY uses the two aMC@NLO mass slices and QCD uses the muon-enriched
pT slices. For eras with a registered Run 3 dileptonic ttbar extension, the
collector combines nominal and extension histograms in proportion to their
signed generator event counts, keeping the single dileptonic cross section.
These are MC cutflows for the nominal OS b-jet selection.

## Current input layout

Most scripts use

```text
/data6/Users/joonblee/SKOutput/Run2UL_v3_Run3_v13/NIsoMuon
```

with era directories

```text
2016preVFP
2016postVFP
2017
2018
2022
2022EE
2023
2023BPix
```

and combined-period aliases where supported:

```text
Run2
Run3
Run2+3
full        # accepted by some plotters as an alias for all eras
```

The most common nominal merged files are

```text
data.root
NIsoMuon_QCD_Inclusive.root
NIsoMuon_DYJets_Inclusive.root
NIsoMuon_DYJets_MG_Inclusive.root
NIsoMuon_tt.root
NIsoMuon_ST.root
NIsoMuon_Top.root
NIsoMuon_Others.root
```

The data-driven scripts additionally produce

```text
NIsoMuon_SS_fit.root
NIsoMuon_DYJets_est.root
```

for the QCD and DY estimates, respectively.

## Main workflow

### 1. Merge analyser outputs

`hadd.sh` constructs the standard process files for nominal, `RunSyst`, and `RunXSecSyst` collections.

Examples:

```bash
source hadd.sh 2023
source hadd.sh Run3 nominal
source hadd.sh Run2 RunSyst
source hadd.sh all all
```

The script can also be executed with `bash hadd.sh ...`.  Missing inputs are skipped rather than terminating the shell.

### Optional top-pT-reweighted ttbar study

Keep the normal production and data-driven QCD/DY templates in the usual base
folder. Produce the optional ttbar samples with the analyzers' `run.sh --flags
all --top-pt-reweight`, then merge them separately:

```bash
source hadd.sh Run2+3 all --top-pt-reweight
# Single era / collection also works:
source hadd.sh 2018 RunSyst --top-pt-reweight
```

The merger is `hadd.sh`. This option merges **ttbar only** under
`NIsoMuon/TopPtReweight/[RunSyst|RunXSecSyst/]<era>/NIsoMuon_tt.root`, including
Run-3 `TTLL_powheg_ext1` where present, and writes the requested Run2/Run3/Run2+3
summaries. In this study, `all` means nominal plus both systematic collections.
`--base-dir PATH` overrides the NIsoMuon base (do not append TopPtReweight).
Missing inputs retain the usual skip behaviour; ordinary merges are unchanged.

To use the reweighted prediction in the usual plotter:

```bash
python3 plotter.py --era Run2 --blind --top-pt-reweight
python3 plotter.py --era 2018 --blind --top-pt-reweight --uncertainty syst+stat --strict
```

Only ttbar and its RunSyst/RunXSecSyst templates are read from the study folder.
Other processes and data use the usual inputs. The QCD-MC normalisation is
calculated using the **unreweighted** prediction and retained, so the ttbar
effect cannot be absorbed into QCD. Existing data-driven QCD/DY estimates are
reused without refitting. Missing reweighted nominal ttbar histograms are errors;
systematic checks follow the existing `--strict` policy. Output names gain
`_TopPtReweight`; normal plot names and defaults are unchanged.

For an overlay of both predictions:

```bash
python3 topptreweight_comparison.py --era Run2 --regions all
python3 topptreweight_comparison.py --era Run3 --regions all
python3 topptreweight_comparison.py --era 2018 --regions sr --variable dimuon_mass --blind --xmax 80
python3 topptreweight_comparison.py --era 2022 --regions bjet-ss --variable all
```

The new script accepts the plotter options (except `--top-pt-reweight`, since it
always compares both). It defaults to all variables, OS BJet, and blinded SR.
Dimuon mass defaults to 5--80 GeV with stat+syst uncertainties in SR; other
variables remain stat-only. Ratio limits default to 0.5--1.5. Explicit `--xmin`,
`--xmax`, `--uncertainty`, and ratio-limit options override these defaults.
The mass defaults also apply when using `--variable all`, without changing
other variables' axis ranges.
Both `topptreweight_comparison.py` (renamed from the former comparison script)
and `dimuon_mass_systematics.py` default to these mass edges:
`5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,22,24,26,28,30,32,34,36,38,40,45,50,55,60,70,80`.
The widths are 1/2/5/10 GeV over 5--20/20--40/40--60/60--80 GeV.
Explicit `--bin-edges` or `--bin-width` overrides this default; a different
`--xmin`/`--xmax` selects regular binning. `--rebin` merges the selected bins.
Kinematic binning and the standalone `plotter.py` defaults are unchanged.
`--regions all` draws SR plus SS BJet and OS LightJet controls. Controls use
QCD/DY MC and statistical bands; SR preserves the requested background methods
and uncertainty mode. Black data points follow the canonical blinding policy;
blinded kinematics retain labelled nominal-Asimov/toy points.

The upper panel has the nominal stack with ttbar at the top
and the reweighted total background as blue open triangles without error bars.
This marker-only style also applies to After/Before in the ratio panel, for
mass and kinematic distributions alike.
Mass plots additionally show nominal-background Asimov open black circles with
Poisson errors sqrt(N_before); their ratio is centred at one with errors
1/sqrt(N_before). These predictions include the blinded interval while observed
data retain the existing blinding. Blinded kinematics keep the canonical
nominal-Asimov/toy point mode without duplicating those points.
Nominal stat/syst bands and all non-ttbar predictions remain unchanged.
Outputs remain under `plots/toppt_comparison` with `_TopPtComparison` names.
With `--save-root`, reweighted graphs retain calculated Poisson errors although
these are not displayed. Additional nominal mass graphs are
`nominal_asimov_poisson_stat` and `nominal_asimov_poisson_stat_ratio`.
Only the displayed data graph is exported, preserving blinding.
No fit inputs or production ROOT files are modified by either plotter.

### 2. Build the DY data-driven estimate

The default production method (`--method nf`) uses one aMC normalisation factor fitted across the full Run for each era or single-Run selection. Use `--nf-scope era` to fit the selected era or group directly. The combined `--era Run2+3` diagnostic fits the combined sample by default.

For each period:

```bash
for era in Run2 Run3 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix; do
    python3 dy_bkg_estimation.py --era ${era} --blind
done
```

The current NF workflow is:

- start from background-subtracted light-jet data;
- derive the central DY normalisation factor from the aMC@NLO DY simulation;
- use the MG LO DY sample as the generator-modelling comparison;
- extract the MC NF in `11 < m(mumu) < 80 GeV`;
- write the final DY estimate to `NIsoMuon_DYJets_est.root`;
- keep the primitive light-jet source and NF metadata under `DYAux/` so that `plotter.py` can propagate `LightJetStat`, `NFStat`, and `NFModel` consistently.

In both B-jet and light-jet regions, subtraction is `Data - QCD MC - Top MC -
Others MC`. Signed bin contents and propagated errors are retained through
rebinning and NF scaling, including in the saved `DYAux/LightJetSource` and
central NF prediction. Do not clip negative fine bins before merging them:
that would discard background contributions in empty data bins and increase
the merged yield. Negative values cannot be shown on the default log-y axis;
the stored histogram contents are nevertheless preserved.

The older parameter-dependent transfer-factor method is retained as a cross-check:

```bash
python3 dy_bkg_estimation.py --era 2023 --method tf --blind
```

### 3. Build the QCD data-driven estimate

The production central QCD template is derived from same-sign data:

```bash
for era in Run2 Run3 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix; do  
  python3 qcd_bkg_estimation.py --mode ss-data --year "$era" --ss-binning adaptive --ss-min-effective-count 10 --ss-max-bin-width 5;   
done
```

`ss-data` fits the SS dimuon-mass distribution and produces the nominal QCD template together with normalisation and analytic-function-envelope shape variations.

SS fits use bin-integrated statistical chi-square over 5--30 GeV, retaining
negative background-subtracted bins. The default `--ss-binning auto` keeps the
original fine bins when the total effective count, `(sum y)^2 / sum(error^2)`,
is at least five events per fine fit bin. Below that threshold it uses 1 GeV
bins up to 11 GeV, 2 GeV bins from 11 to 21 GeV, and one 21--30 GeV tail bin.
This stabilises sparse samples such as 2022 without coarsening every era.
Use `--ss-binning regular` or `--ss-binning legacy` to select either binning
explicitly; `--rebin` then merges those bins further. Output ROOT template
binning is unchanged.

For bin edges determined from each sample's statistics, use the explicit
`--ss-binning adaptive` option (`auto` retains the two-scheme selection above):

```bash
python3 qcd_bkg_estimation.py --mode ss-data --era 2022 \
    --ss-binning adaptive --inspect-binning
python3 qcd_bkg_estimation.py --mode ss-data --era 2022 \
    --ss-binning adaptive --ss-min-effective-count 25 --ss-max-bin-width 5
```

Adaptive binning starts at 5 GeV and merges adjacent native ROOT bins (currently
0.02 GeV over 0--150 GeV). It closes each bin at the first edge satisfying
`Neff = max(sum y, 0)^2 / sum(error^2) >= --ss-min-effective-count` (default 25,
equivalent to at most 20% relative statistical error for a positive sum), or
before the next native bin would exceed `--ss-max-bin-width` (default 5 GeV).
It stops at 30 GeV. An under-target final remainder merges backwards if the
base width cap allows it. As for QCD MC, **whole adaptive bins are then merged**
until `width >= max(0.1 GeV, 0.02 * final bin centre)`. Native boundaries are
respected, and a narrow final remainder merges backwards; this final step can
exceed the base adaptive width cap. The statistical target is unchanged.
This rule applies to `--ss-binning adaptive`; fixed `auto/regular/legacy`
selection is unchanged. The selected edges are printed and can vary by era;
combined periods use the histogram summed over their eras before selecting edges.

All original positive **and negative** `Data - Top - Others` bin contents enter
the signed merged yield, and all variances add. Only a nonpositive **merged**
yield receives a zero bin-selection score. Clipping individual negative input
bins to zero would artificially increase the yield. Sparse or negative bins
that cannot reach the target within the width cap remain in the chi-square
with their signed contents and original propagated errors. Thus the precision
target is not guaranteed for every bin. Bins with zero error follow the existing
chi-square exclusion. The choice of data-dependent edges can still change the
fit; preserving signed yields does not make adaptive binning unbiased.

The native grid and the exact 5/30 GeV boundaries are respected. Binning outside
the fit range and output ROOT template binning are unchanged. `--rebin` acts
after adaptive selection and can exceed its width cap; use the default
`--rebin 1` to keep the selected bins. `--inspect-binning` prints the final
fit-bin edges, signed yields, errors, effective counts and under-target bins,
then exits without fits or output writes.

The SS minimizer fits `log(A)` within a common positive amplitude domain,
instead of a seed-dependent linear amplitude box. Multi-start seeds transfer
the ERF/logistic turn-on widths and include the nested `n=0` exponential and
`k=0` power limits. Stored anchors still contain the physical amplitude `A`.
The six model families, nominal Power x Exp x Logistic choice, transfer
normalisation, shape-envelope convention, and QCD-MC objectives are unchanged.

**Do not normally run the commands above in parallel with `&`.**  Each SS fit updates the same `NIsoMuon_SS_fit_anchors.json` catalogue.  Sequential execution avoids concurrent read/modify/write races in that shared file.

#### 2016postVFP SingleMuon F/G/H diagnostics

To inspect and fit each period separately, without changing the full-era QCD
estimate:

```bash
for period in F G H; do
    python3 qcd_bkg_estimation.py --mode ss-data --year 2016postVFP \
        --data-period "$period" --ss-binning adaptive \
        --ss-min-effective-count 10 --ss-max-bin-width 5 || break
done
```

This reads `Skim_NIsoMuon_SingleMuon_<PERIOD>.root` in the usual
`NIsoMuon/2016postVFP` input directory instead of `data.root`. It fits
`SS Data(period) - Top(full era)*L_period/L_MC - Others(full era)*L_period/L_MC`
over the usual 5--30 GeV range. Data are not scaled. MC contents and errors
receive the same luminosity factor, so their variances receive its square;
signed residual bins remain in the fit. MC shapes/SFs are the existing full-era
ones, with luminosity scaling for this period comparison.

The default recorded luminosities are derived by summing the certified runs in
the [CMS 2016 per-run luminosity table](https://opendata.cern.ch/record/1059/files/2016lumi.txt)
(`23v1`, composite normtag; values are in fb^-1):

| Period | Certified runs used | Luminosity [fb^-1] |
| --- | --- | ---: |
| F, postVFP only | 278769, 278801, 278802, 278803, 278804, 278805, 278808 | 0.418771191 |
| G | 278820--280385 | 7.653261226 |
| H | 281613--284044 | 8.740119303 |

Their sum, 16.812151720 fb^-1, agrees with the actual full-era MC normalisation
16.812151722482 fb^-1 in SKFlat `Event::GetTriggerLumi("Full")` to the precision
of the published table. The denominator uses that MC normalisation, rather
than the rounded 16.8 fb^-1 plot label. F must not use the luminosity of the
entire Run2016F period, which also includes preVFP data.
Use `--period-lumi-fb VALUE --mc-lumi-fb VALUE` to supply the actual values if
your certification/trigger selection or MC production normalisation differs.
These overrides require `--data-period`.

Each period prints SS Data, luminosity-scaled Top/Others and their residual in
5--9, 11--15, 5--30 and 11--80 GeV. Fit figures have their own period label and
luminosity, and filenames end in
`2016postVFP-SingleMuon_<PERIOD>-AllFits.pdf/.png` in the usual plot directory.
`--inspect-binning` prints the period inputs/yields and fit-bin diagnostics
without fitting. This option is restricted to individual 2016postVFP SS-data
diagnostics: it reads no OS observations, applies no OS transfer factor, and
does not write production anchors or `NIsoMuon_SS_fit.root` templates.
It cannot be combined with `--validate-qcd-double-ratio` or
`--uncertainty-diagnostics`, which are full-era operations.

`plotter.py` also accepts `--data-period F/G/H`, with the same luminosities and
`--period-lumi-fb` / `--mc-lumi-fb` overrides. For SS mass comparisons:

```bash
for period in F G H; do
    python3 plotter.py --era 2016postVFP --data-period "$period" \
        --variable dimuon_mass --dimuon-sign ss --unblind \
        --qcd-method mc --dy-method mc --uncertainty stat --strict || break
done
```

For OS comparisons with the existing data-driven estimates:

```bash
for period in F G H; do
    python3 plotter.py --era 2016postVFP --data-period "$period" \
        --variable dimuon_mass --blind --uncertainty syst+stat --strict || break
done
```

Use `--unblind` only when deliberately inspecting OS observations in the search
window. The existing blinding and QCD-MC normalisation prescriptions are retained;
QCD-MC normalisation uses the selected period data after all predictions are
luminosity-scaled. `--no-qcd-normalise` preserves absolute MC normalisation for
comparisons of rates per unit luminosity.

Period data counts/errors are not luminosity-scaled in event plots. Full-era
MC, signal and DD template contents/errors, and their systematic responses,
are multiplied by `L_period/L_MC`. For `xsec` plots the usual additional division
by the selected period luminosity applies. DD statistical uncertainties remain
those of the full-era estimate times this scale; they are not statistics of a
new period-specific fit. QCD transfer and DY NF metadata remain full-era, and
their consistency checks are retained. This tests whether the existing era
prediction describes each period, assuming full-era shapes/SFs and rates per
unit luminosity. It does **not** derive F/G/H-specific QCD or DY estimates or
consume the SS-only diagnostic fits above. The log and DD plots state this
assumption. No production inputs are written.

Plots use the period luminosity and `SingleMuon F/G/H` label, and filenames start
with `2016postVFP_SingleMuon_<PERIOD>_`, so they do not overwrite full-era figures.
A missing period data file/histogram is fatal, without falling back to merged
data. `--qcd-normalisation-diagnostics` is restricted to full-era producer-input
audits and cannot be combined with `--data-period`.

#### Jet kinematics of previously selected QCD events

For the previously traced `QCD_Pt-120To170_MuEnriched` selected SS events,
`qcd_selected_jet_diagnostics.py` reads only their recorded file-local entries:

```bash
python3 -u qcd_selected_jet_diagnostics.py \
    --source-report plots/qcd_event_sources_2016postVFP.json \
    --sign ss --mass-range 11 80 2>&1 | tee plots/qcd_selected_jets_postVFP.log
```

Use `--input original` to inspect the uniquely matched original files instead
of the skim (default). The existing source-trace JSON is required. Event IDs
are checked exactly, including the 64-bit event number. All AK4 jets are
printed with their vector index, stored `jet_pt`, nominal JER factor,
`jet_pt * jet_smearedRes`, eta/phi, DeepJet (`jet_DeepFlavour`) and tight jet ID
when present. This follows the nominal MC `AnalyzerCore::GetAllJets()` pT
convention. Stored `jet_pt` is not an uncorrected raw jet pT. The output contains
all jets without selection cuts; the old audit did not record selected dimuon
jet/tag jet indices. Do not interpret the leading stored jet as the selected
dimuon jet automatically. Inputs, weights and production outputs are unchanged.

For other eras without a source-trace JSON, read a completed selected-event
audit directly (one selected audit directory at a time):

```bash
find plots/qcd_weight_audit -type f -name 'selected_weights_0.root'
python3 -u qcd_selected_jet_diagnostics.py \
    --audit-dir plots/qcd_weight_audit/<ERA_AUDIT_DIRECTORY> \
    --sign ss --mass-range 11 80
```

The audit directory must contain `manifest.json` and all `selected_weights_*.root`
outputs. Recorded job counts are checked, and duplicate fills are rejected.
This reads saved selection results for any era; it does not reconstruct selection
from a merged histogram or run a new replay. Audit-only mode reads IDs from the
skim at the recorded entry, without an independent original-file ID match.
`--input original` therefore still requires a verified source-trace JSON.
A zero-yield window is reported successfully with zero selected fills, including
the previously audited 2016preVFP SS 11--80 window. To compare actual jets in that
era use SS 5--9 or OS 11--80, explicitly choosing `--sign` / `--mass-range`.

#### Statistical uncertainty of the QCD prediction

Individual-era `ss-data` production now also writes `QCDStat/metadata` into both
copies of `NIsoMuon_SS_fit.root`. Central fits, transfer factors, Norm/Shape
contents and zero TH1 errors are retained. The metadata contain the SS central
fit covariance in `(log(A), n, k, m0, w)` coordinates and the primitive Sumw2
transfer statistics, including the shared DY NF-stat contribution.

SS-fit yield statistics are calculated in `qcd_bkg_estimation.py`; the ROOT-free
`qcd_common_transfer.py` contains common-transport fitting/validation and
cross-era statistical rules. No separate statistical execution is required. Alongside the existing
templates, each ROOT file stores `QCDStat/CentralYield`, `FitGradient_0` through
`FitGradient_4`, and `NFGradient_low_transfer`/`NFGradient_mc_double_ratio`.
These histograms contain native-bin yield derivatives, with covariance and
transfer variances in `QCDStat/metadata` (`NPS26009_QCDStat_v4` for Run-shared data and MC, v3 for shared MC only, and v2 for era-local methods). Consumers sum
the stored derivatives over their actual window before propagating covariance.
This preserves fitted-bin and low/high-transfer correlations; summing per-bin
statistical errors in quadrature would not. `plotter.py` and the Combine workflow
only read the ROOT information; they do not rebuild or refit the SS function.
Covariance status 2 or 3 is accepted, including parameter-boundary solutions
such as `n = 0`. Where needed, Minuit2 regularises the covariance to be positive
definite. The returned matrix is used directly, and its status, regularisation
flag and boundary parameters are recorded in ROOT and the diagnostic reports.
Missing DY NF metadata or unavailable/non-finite statistical propagation
prevents replacement of the production ROOT output.

Low-data NF-stat and SS-fit-stat share SS events. For plotting, the default
Run-shared method uses a conservative linear sum of the shared low-data error
and the quadrature sum of the era-local SS-fit errors within each Run. The
independent MC transport contribution is then added in quadrature.
With `run-common`, the linear bound is computed per era before combining, and
the MC term is still shared within the Run. Era-local methods retain the
full `sigma_NFstat + sigma_SSfitStat` bound.
The existing NF-modelling and functional-form uncertainties remain separate.
`plotter.py` includes these statistics per plotting-bin integral, summing shared transfer
responses before squaring, even in mass `stat-only` mode. It reads only the
nominal QCD file for this purpose. Final `syst+stat --strict` plots also retain the
existing Norm/Shape and other background uncertainties.

For each era, the mass plot audits the stored transfer primitives: the 5--9 GeV
QCD prediction uses `R_data(low)`, and the 11--80 GeV prediction uses
`R_data(low) * D_common(Run2 or Run3)` by default. Legacy methods remain explicit
options below. These factors are already contained in
the SS-fit template; the plotter does not apply another normalisation. In
`syst+stat` mode it checks the QCD Norm pair against the stored log-symmetric
data/MC factor and the DY central contents/errors against
`DYAux/LightJetSource * DYAux/NF_aMC`. `--strict` rejects mismatched inputs.

For **blinded QCD-MC mass validation** (`--qcd-method mc --blind`), the separate
MC scale factor `(Data - selected non-QCD backgrounds) / QCD MC` is calculated
from native 5--9 GeV bins before display rebinning. Changing `--xmin`, `--xmax`,
or plotting bin edges cannot bring high-mass OS data into this calibration.
Asimov/toy displays continue to use factor 1; object-validation and unblinded
validation retain their existing normalisation prescription.

The mass `syst+stat` band follows the current Combine correlations: PU, muon ID
and muon scale are coherent within each run; JES, JER and muon trigger remain
era-specific. Luminosity uses the same multiyear Cholesky components and
coefficients as `higgs_combine/NIsoMuon/limit_workflow.py`.

Regenerate the individual-era QCD ROOT files for the new derivative storage format
before rebuilding Combine cards. Older metadata-only ROOT files are rejected:

```bash
for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix; do
    python3 qcd_bkg_estimation.py --mode ss-data --year "$era" \
        --ss-binning adaptive --ss-min-effective-count 10 --ss-max-bin-width 5 \
        --uncertainty-diagnostics
done
```

The diagnostic report also shows `sigma_current_model = hypot(form, normModel)`
and its ratio to SS-fit-stat, matching the comparison of existing modelling
uncertainties with the central-fit statistical error. The report's default
12/30/70 GeV windows have a +/-1% half-width; production cards use their actual
signal-resolution counting windows. Existing cards/limits are not updated by
running this producer alone.

QCD simulation is used as a modelling/cross-check fit. The default `auto`
objective now selects the same bin-error **chi-square** family as the SS fit,
using MC Sumw2 errors and bin-averaged predictions. Plot quality labels show
`chi2/ndf`. Weighted likelihood and log-chi-square remain explicit cross-checks
(`--fit-objective weighted-likelihood` or `--fit-objective log-chi2`), with their
actual objective statistics retained in logs/JSON. All plot annotations show
the same ordinary **data `chi2/ndf`**, even when a different objective is fitted.

All MC fit objectives apply a **one-sided soft constraint** to the exponent `n`
in the two Power x Exp families (ERF and Logistic), with default width **0.2**.
Writing `P = [max(0, 1-n)/width]^2`, the minimised functions are
`chi2_data + P`, `log_chi2_data + P`, and `NLL_weighted + P/2`, respectively.
The penalty is zero above 1; it discourages smaller values without forbidding
them. The existing hard bounds (including `n=0`) and mass predictions are
unchanged. The penalty is added once to a custom Minuit2 objective, including
all multistart, ERF-to-Logistic transfer and recovery stages. Candidate selection
uses the total objective. The plotted `chi2/ndf` contains **data chi2 only**;
logs and MC JSON record data chi2, penalty and total separately. Covariance
comes from the penalised objective. Weighted likelihood retains ROOT's
weight-square Hessian covariance correction at the fitted minimum, including
the independent `P/2` constraint once in each Hessian, without multiplying it
by event weights. The squared-weight Hessian is evaluated in physical parameter
coordinates without refitting. A failed correction marks the fit invalid. log-chi2's
weighted-likelihood prefit uses the same width as its refinement. This is a regularisation preference, not
an extra measured event or a calibrated goodness-of-fit contribution.

Use `--power-exp-n-soft-width 0.1` for a stronger preference, `0.5` for a weaker
one, or **`--power-exp-n-soft-width 0`** for the previous unconstrained fit.
Enabled outputs receive `-Nsoft1w0p2` (or the chosen width) so different choices
do not overwrite one another. A fit JSON is also saved for full-range MC fits
when this constraint is enabled. `soft_penalty` is the actual objective
contribution (`P/2` for NLL); `soft_penalty_chi2` stores `P`. SS fits/production
templates remain unchanged; a positive width is supported only in MC mode.

```bash
for era in Run2 Run3 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix; do
    python3 qcd_bkg_estimation.py --mode qcd-mc --year "${era}" --fit-objective chi2
done
```

QCD-MC fits now default to adaptive binning with `--mc-min-effective-count 10`
and a base adaptive width cap of `--mc-max-bin-width 5` GeV. Within each of
5--9, 9--11 and 11--80 GeV, native bins are merged towards that statistical
target, then whole adaptive bins are merged until their width is at least
`max(0.1 GeV, 0.02 * mass)`, where mass is the **final bin centre**. For example,
the minimum widths at 10, 30 and 70 GeV are 0.2, 0.6 and 1.4 GeV. Widths round
up to available adaptive boundaries. A narrow final remainder merges backwards
within its segment; the final width can therefore exceed the base adaptive cap.
The target is a **weighted effective count**, `max(sum w,0)^2 / sum(w^2)`,
not a count of ten generated events. Signed yields and Sumw2 are preserved,
and no bin crosses 9 or 11 GeV. SS binning defaults are unchanged.
The 9--11 GeV fit veto and objective remain unchanged. SS adaptive fits use the
same minimum-width rule, with their own statistical target and fit boundaries.
Use `--mc-binning legacy` to restore the previous fixed MC binning. These MC
options have no effect in `ss-data` mode. To inspect without fitting or writing:

```bash
python3 qcd_bkg_estimation.py --mode qcd-mc --year Run3 --inspect-binning
```

To test extrapolation from a **5--30 GeV MC fit to 80 GeV**, use the same
producer with independent fit and display ranges:

```bash
python3 qcd_bkg_estimation.py --mode qcd-mc --era Run2+3 \
    --fit-objective chi2 --mc-fit-range 5 30 --mc-plot-range 5 80
```

Replace `Run2+3` with an individual era, `Run2` or `Run3` as needed; combined
histograms are summed before fitting. All six existing function families are
fitted only inside 5--30 GeV, still excluding 9--11 GeV, then extrapolated with
their fitted amplitudes unchanged. Fit/display boundaries must coincide with
native ROOT bin edges; they are protected before adaptive binning and `--rebin`
so high-mass events cannot enter low-mass fit bins. High-mass MC remains
adaptive, without the SS diagnostic's fixed tail bin.

Custom-range outputs have a `-Fit5to30-Plot5to80` suffix and include PDF/PNG,
the full displayed fit/MC ratio, and a JSON held-out comparison for each model
(status/covariance, parameters, per-bin MC/predictions and integrated yields).
The grey ratio band and held-out `chi2/nBin` use **MC Sumw2 only**; they do not
include fitted-parameter uncertainty or provide a calibrated goodness-of-fit
p-value. Read the fit acceptance flag before interpreting an extrapolation.
Fit plots keep the central **Power x Exp x Logistic** curve solid and draw all
five alternatives dashed. A pale transparent orange **shape envelope** is
drawn behind curves/points in both panels: central +/- the largest absolute
alternative deviation, with the lower edge clipped at zero. The upper panel
samples the smooth densities; the ratio band uses bin-averaged predictions,
matching the additive maximum-deviation prescription of the production shape
templates. This band contains functional choice only, without parameter-statistical
or normalisation errors; the existing grey MC-statistical ratio band is separate.
An unaccepted/missing required fit suppresses the shape band with a warning.
These are display changes; fitted parameters and production ShapeUp/Down
templates are unchanged.
Point drawing now copies `qcd_ss_fit_range_comparison.py`: an explicit black
`TGraphAsymmErrors`, marker 20 with size 0.5, horizontal half-bin widths,
vertical statistical errors and `PZ SAME` (no error-bar caps). On log-y the
drawn lower error is clipped at the display minimum; histogram contents and
fit errors remain unchanged. MC cross-checks
may run in parallel for different eras/combined periods; they read SS anchors
but do not update the shared catalogue. For example:

```bash
for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix Run2 Run3 Run2+3; do
    python3 qcd_bkg_estimation.py --mode qcd-mc --era "${era}" \
        --mc-fit-range 5 30 --mc-plot-range 5 80 &
done
wait
```

These MC-only controls do not write SS anchors or production ROOT templates.
Without the range options, the existing 5--80 GeV fits and filenames are
unchanged. `--mc-fit-range/--mc-plot-range` are rejected in SS-data mode.

`QCD_TRANSFER_LOW_WINDOW` and `QCD_TRANSFER_HIGH_WINDOW` in
`qcd_bkg_estimation.py` govern both the transfer-factor calibration windows and
the output-template support. Nominal, Norm/Shape and statistical derivative
integrals all use these constants. Changing the low window to `(6.0, 9.0)`
also makes the QCD prediction below 6 GeV zero; it is not a calibration-only
change. Regenerate the affected ROOT templates after changing these windows.
The separate `plotter.py` low window governs blinded QCD-MC validation
normalisation, not the SS-data estimator's factor calculation.

Individual-era SS templates accept `--transfer-method`:
`run-shared` (default) computes one low-mass data OS/SS ratio per Run by
dividing the sum of background-subtracted OS yields by the corresponding SS
sum in 5--9 GeV. It multiplies that ratio by the existing Run-common MC double
ratio for 11--80 GeV. The inputs for all four eras of that Run must be available.
The two factors apply to each era's own fitted SS spectrum. Low-data and MC
transport statistical shifts are shared within the Run. For plotting, the
shared low-data contribution and combined SS-fit error enter a conservative
linear bound because their covariance is unknown; the independent MC term is
then added in quadrature.
`run-common` retains an era-local low-mass data ratio with Run-common MC
transport. `era-specific` uses the same era's MC double ratio; `data-low` uses
the era's low-mass data ratio in both windows.

The old option `--qcd-transfer-method` remains an alias, and the old value
`mc-double-ratio` is an alias for `era-specific`.

```bash
python3 qcd_bkg_estimation.py --mode ss-data --year 2016postVFP \
    --ss-binning adaptive --ss-min-effective-count 10 --ss-max-bin-width 5 \
    --transfer-method data-low
python3 plotter.py --era 2016postVFP --unblind --variable dimuon_mass \
    --uncertainty syst+stat --qcd-normalisation-diagnostics --strict
```

The method is recorded under `QCDStat/metadata`; the plotter reads it from the
ROOT file without another method option. Switching methods regenerates the
same `NIsoMuon_SS_fit.root` output, including nominal, Norm/Shape and statistical
basis histograms. `qcd_yield_diagnostics.py` also reports the selected method and
distinguishes the measured MC double ratio from the applied transport.

To verify that a regenerated template reaches the final plot, use the existing
`plotter.py ... --qcd-normalisation-diagnostics --strict` command above and check
`[qcd-transfer-check]` for `method=run-shared` and
identical `T_high` values within each Run. The individual-era producer log must also end in
`[SAVE] .../<ERA>/NIsoMuon_SS_fit.root` and `[DONE]` for each era. A validation
report alone does not replace a template, and regenerating a template does not
redraw an existing final plot. The `FitPlot_FnVariation-SS_fit_...` figures show
SS shapes before OS transport, so their normalisation does not acquire the
common factor. The low window receives the Run-shared data factor. The high window also
receives the Run-common MC double ratio.

A compatible common MC double ratio tests era dependence of MC transport, not
closure with observed OS residuals. Relative to `data-low`, the high-mass QCD
yield is multiplied by `D_common` for identical SS shapes and low-data inputs.
Relative to `era-specific`, it is multiplied by `D_common/D_era`. The common
method can therefore change the central yield substantially even when the
compatibility test passes. Use the read-only yield audit below to check closure
and stored/current input agreement separately.

`data-low` retains the current low-mass data/MC `QCD_norm`
modelling comparison in both regions and propagates the common data-ratio
statistics, without MC transport statistics. Shape fits and mass windows are
unchanged. QCD MC inputs remain required for the modelling comparison and
diagnostics. Older files without a method field are treated as
`era-specific`. The per-era method continues to store `mc-double-ratio` in
ROOT metadata so existing plotter and Combine consumers remain compatible;
User-facing logs display `era-specific`. For compatibility with derivative-basis
consumers, the legacy `mc_double_ratio`/`double_ratio_variance` metadata keys contain the
applied transport (1/0 in `data-low`); measured MC values are retained separately
as `measured_mc_double_ratio` and `measured_double_ratio_variance`.
Run individual eras sequentially; combined periods write only SS anchors.
Pass `--transfer-method era-specific` explicitly to restore the previous
per-era MC prescription by regenerating that era's template.

#### Common MC transport validation

Run this before regenerating the templates:

```bash
python3 qcd_bkg_estimation.py --mode ss-data --year Run2+3 \
    --validate-qcd-double-ratio
```

This reads only `NIsoMuon_QCD_Inclusive.root` OS/SS histograms in each era,
using `QCD_TRANSFER_LOW_WINDOW` and `QCD_TRANSFER_HIGH_WINDOW`. It writes
`plots/QCDDoubleRatioValidation_Run2.{json,csv,pdf,png}` and the corresponding
Run3 files. It never reads observed OS data or changes SS fits, anchors or
production ROOT templates. `--year Run2`, `Run3` or one individual era selects
its Run; `Run2+3` validates the two Runs separately.

The estimator is a constant GLS fit to era `log(D)` values, with first-order
variance `sum(Sumw2 / yield**2)` over the four disjoint MC primitives. It is
not the double ratio of merged era histograms, whose low/high era mixture can
change. Reports contain each ratio and log-normal 1-sigma interval, all four
primitive yields/Sumw2/effective counts, leave-one-out pulls, global chi-square,
ndf and p-value. Pulls include the covariance between an era and the fit to the
other eras. Being statistically compatible does not establish equality; the
test includes no detector/generator modelling uncertainty. Sparse effective
counts trigger an approximation warning. Validation-only exits 2 on a failed
compatibility test; it does not inflate errors or tune the central factor.

All four era files and stored Sumw2 are required: missing inputs are errors,
not grounds to silently omit an era. MC statistical independence across eras
is the default assumption. If event samples are reused/correlated, supply a
statistical covariance JSON with `--qcd-transfer-log-covariance PATH`. Its format
is `{ "Run2": { "eras": [...], "log_covariance": [[...], ...] }, "Run3": ... }`,
in the era order recorded in the reports; diagonal entries must match the
primitive Sumw2 propagation. The covariance must be positive definite and must
come from an actual shared-sample calculation, not arbitrary error inflation.

Individual-era default production automatically repeats this validation before
fitting. A p-value below `--qcd-transfer-validation-pmin` (default 0.05) stops
production before changing fits/anchors/templates. An explicit
`--allow-incompatible-qcd-transfer` overrides the check and retains the failure
in the report/metadata. Validation-only still returns 2 on failure.

After validation, regenerate all affected era templates sequentially with the
usual adaptive-binning commands. A common-fit input fingerprint is stored in
each ROOT file; plotting/card generation rejects mixed common/legacy templates
or different common fits within one Run. The plotter reads the method directly.
`QCD_norm` compares the applied low-mass data factor with the era's low-mass
MC ratio. The default templates write v4 metadata. Use the updated
`higgs_combine` reader when rebuilding cards from them; older consumers need
v4 support before they can use these templates.

The QCD-MC fit excludes `9 < m(mumu) < 11 GeV`.  The OS/SS transfer diagnostics use `5 < m(mumu) < 9 GeV` as the low-mass region and `11 < m(mumu) < 80 GeV` as the high-mass region.

To diagnose a low QCD data-driven yield using existing ROOT files:

```bash
python3 plotter.py --era 2016postVFP --unblind --variable dimuon_mass \
    --uncertainty syst+stat --qcd-normalisation-diagnostics
```

This prints native-bin event counts and writes
`plots/2016postVFP_qcd_normalisation_diagnostics_unblind_data-driven.json`.
It reports the low/high windows plus high-mass subwindows split at 20 and 30 GeV:
SS-fit/background-subtracted SS data, SS-fit/SS MC, the applied transfer,
local MC OS/SS, DD/MC, and OS-residual/DD. The latter is a required closure
scale for diagnosis only; no factor is applied to the data-driven prediction.
SS-fit, SS-residual and OS-residual yields and the residual OS/SS ratio are
printed directly. Undefined ratios with a non-positive denominator are labelled
separately from blinded OS observations.
The yield decomposition is
`DD/MC = (SS-fit/SS-MC) * (applied transfer/local MC OS/SS)`.
In the low window, DD/OS residual equals SS-fit/SS residual if the calibration
inputs match; the OS/SS anchor alone does not force the fitted integral to match
the observed SS integral.

The report uses the producer's subtraction (OS: Top + DY DD + Others;
SS: Top + Others), also compares Top with the plotter's tt + ST, and compares
stored transfer primitives with current inputs. New producer files record actual
window endpoints; older files infer template support from NF derivatives and
label it explicitly. Existing matching files can be diagnosed without a refit.
With `--blind`, OS-data closure is omitted for windows intersecting the blinded
interval. MC-mode reports also record the MC scale used by the plotter: an
unblinded MC plot is normalised over its displayed range, whereas DD QCD is
transported from the low-mass anchor without another normalisation.

### 4. Make the final dimuon-mass plots

A typical full production loop is

```bash
for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix Run2 Run3 Run2+3; do
    python3 plotter.py --era ${era} --blind --variable dimuon_mass \
        --uncertainty syst+stat --draw-signal --xmax 80 \
        --signal-scale 0.01 --ymin 0.01
done
```

For the dimuon mass, the intended final plot uses the data-driven QCD and DY inputs unless a cross-check explicitly requests MC backgrounds.

### 5. Make validation plots

Nominal MC-background validation in the b-jet OS category:

```bash
for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix Run2 Run3 Run2+3; do
    python3 plotter.py --qcd-method mc --dy-method mc --era ${era} \
        --blind --variable all --ymin 0.5
done
```

Same-sign b-jet validation:

```bash
for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix Run2 Run3 Run2+3; do
    python3 plotter.py --qcd-method mc --dy-method mc --era ${era} \
        --unblind --variable all --ymin 0.5 --dimuon-sign ss
done
```

Light-jet validation:

```bash
for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix Run2 Run3 Run2+3; do
    python3 plotter.py --qcd-method mc --dy-method mc --era ${era} \
        --unblind --variable all --ymin 0.5 --jet-flavour light-jet
done
```

### 6. Convener-review diagnostic studies

The dedicated Run-2 SKFlatAnalyzer modes `ConvenerStudy` and
`DYValidationDRStudy` write the histograms used for the current convener
cross-checks.  For the first-pass 2018 study, merge the analyzer outputs with

```bash
source hadd.sh 2018 ConvenerStudy
source hadd.sh 2018 DYValidationDRStudy
```

Then make all current diagnostic plots with

```bash
python3 convener_studies.py --era 2018 --study all
```

or run one study at a time:

```bash
python3 convener_studies.py --era 2018 --study lepton-veto
python3 convener_studies.py --era 2018 --study jet-composition
python3 convener_studies.py --era 2018 --study dijet-mass
python3 convener_studies.py --era 2018 --study dy-vr
```

The default merged input directories are

```text
/data6/Users/joonblee/SKOutput/Run2UL_v3_Run3_v13/NIsoMuon/ConvenerStudy/2018
/data6/Users/joonblee/SKOutput/Run2UL_v3_Run3_v13/NIsoMuon/DYValidationDRStudy/2018
```

and can be overridden with `--convener-dir` and `--dy-vr-dir`.

The diagnostics are intentionally separate from the nominal background
workflow:

- **lepton-veto:** compares the selected yield before and after the additional
  electron veto, tau veto, and combined veto, and writes
  `lepton_veto_yields.csv`;
- **jet-composition:** compares the shape-normalised dimuon-jet constituent
  multiplicity and charged-hadron energy fraction for QCD, DY, Top, and chosen
  signal masses;
- **dijet-mass:** compares the shape-normalised
  `m(j_mumu,j_tag)` distribution;
- **dy-vr:** performs the orthogonal
  `DeltaR(mu, reference jet)>0.4` data closure test.  It subtracts QCD, top,
  and minor MC backgrounds in the b-jet and light-jet validation categories,
  derives the aMC@NLO DY transfer factor in `11<m(mumu)<80 GeV`, and compares
  the target data with the scaled light-jet source.  The bin-by-bin values are
  also written to `dy_validation_drgt0p4.csv`.

The ConvenerStudy plots are MC-only and do not display signal-region collision
data.  The DY validation-region plot uses collision data only in the explicitly
orthogonal validation selection.

## File guide

| File | Role | Why it exists |
| --- | --- | --- |
| `hadd.sh` | ROOT-file merger | Converts many analyser outputs into the standard process files expected by the rest of the workflow. Keeps aMC and MG DY samples separate and builds `tt`, `ST`, `Top`, `QCD`, `Others`, and data files. |
| `dy_bkg_estimation.py` | DY data-driven estimate | Builds the light-jet-data-based DY prediction. NF is the production method; TF is retained for closure/model cross-checks. |
| `qcd_bkg_estimation.py` | QCD data-driven and MC fits | Fits SS data for the production QCD shape and uncertainties, and fits QCD MC for validation/model studies. |
| `qcd_common_transfer.py` | Shared QCD transport and statistics | Imported by the estimator and main plotter; fits the common Run-2/Run-3 MC double ratio and preserves its correlation across eras. Required for production. |
| `qcd_yield_diagnostics.py` | QCD yield and closure audit | Reads component yields, SS-fit closure and stored/current transfer inputs without changing templates. |
| `NIsoMuon_SS_fit_anchors.json` | QCD fit-anchor catalogue | Stores SS fit results used to initialise/anchor later QCD fits across eras and combined periods. This is shared state, so concurrent writers should be avoided. |
| `plotter.py` | Main final/validation plotter | Reads nominal and systematic ROOT templates, combines eras, applies blinding, builds uncertainty bands, overlays signals, and produces the standard CMS-style plots. |
| `plotter_qcdseparate.py` | QCD composition validation | Replaces inclusive QCD with the individual QCD `pT`-binned MuEnriched samples to check which generated `pT` bins dominate a distribution. One common QCD normalisation factor preserves their relative composition. |
| `os_ss_comparison.py` | OS/SS QCD validation | Compares QCD-MC and `Data - nonQCD` OS/SS behaviour. In OS, DY subtraction uses `NIsoMuon_DYJets_est.root`; in SS, only Top and Others are subtracted. |
| `id_eff.py` | Muon-ID tag-and-probe | Self-contained J/psi/Z efficiency and scale-factor measurement. The C++ fit implementation is embedded in the Python script and compiled through ROOT ACLiC. |
| `trig_eff.py` | Trigger-efficiency measurement | Projects the analyser's 2D trigger-efficiency histograms into the required eta regions and pT binning, then makes data/MC efficiency and SF plots. |
| `convener_studies.py` | Convener-review diagnostics | Plots the dedicated 2018 electron/tau-veto, dimuon-jet composition, dijet-mass, and orthogonal DY data-closure studies written by the SKFlatAnalyzer diagnostic modes. |
| `sigFit.py` | Signal mass-shape fit/interpolation | Fits signal dimuon-mass distributions with a double Crystal Ball or Gaussian, parameterises `sigma_m / m` versus mass, and optionally builds interpolation products, closure information, yields, and signal systematic bookkeeping with `--build-interpolation`. |

## Important analysis conventions

### Region naming

The main signal-region histogram directory is based on

```text
OS_POGMedium_tight_BJet_NIsoDimuon
```

with corresponding SS and light-jet control/validation regions constructed by the individual scripts.

### Blinding

Blinding is an analysis constraint, not a plotting preference.  The current plotting/background-estimation code uses an `11–80 GeV` blinded/search interval in the relevant SR workflows.  Do not unblind or change the interval merely to simplify a test.  Use explicitly unblinded control regions for validation.

### Background philosophy

For the final dimuon-mass result:

- QCD: data-driven SS fit;
- DY: data-driven light-jet estimate multiplied by the DY NF;
- ttbar, single top, and Others: simulation.

MC-only QCD or DY modes are validation/cross-check modes unless explicitly requested otherwise.

### Systematic uncertainties

`plotter.py` contains the current template naming and correlation model used for the final plotting/statistical workflow.  It checks experimental, b-tagging, QCD, DY, PDF, alphaS, and scale inputs by process/era.  When changing systematic handling, update producers and consumers together and use `--strict` to expose missing required templates.

Example:

```bash
python3 plotter.py --era Run2 --variable dimuon_mass --blind \
    --uncertainty syst+stat --strict
```

## Object-efficiency and signal-fit utilities

Muon ID:

```bash
python3 id_eff.py --year 2023
python3 id_eff.py --year all
python3 id_eff.py --year 2023 --inspect-hists
```

Trigger:

```bash
python3 trig_eff.py --year 2023
python3 trig_eff.py --year Run2
python3 trig_eff.py --year Run3
python3 trig_eff.py --year 2023 --inspect-hists
```

Signal resolution/interpolation:

The default DCB fit uses a mass interval of `m(Z') +/- 7% * m(Z')` for every
mass hypothesis, with a Gaussian core covering at least `m(Z') +/- 1% * m(Z')`.

```bash
python3 sigFit.py --era Run2
python3 sigFit.py --era Run3
python3 sigFit.py --era Run2 --build-interpolation --interpolation-step 1
```

## QCD yield and OS/SS diagnostic examples

For a read-only native-yield audit of the four Run-2 eras:

```bash
python3 qcd_yield_diagnostics.py --unblind
python3 qcd_yield_diagnostics.py --era 2016preVFP 2016postVFP --unblind
```

This prints OS/SS Data, tt/ST/Top/Others, DY MC, OS DY DD, raw QCD MC and
OS QCD DD yields in the stored low/high transfer windows, 11--15 GeV and
each 1-GeV bin there. It reports residual/MC and OS/SS ratios, SS-fit closure,
current/stored transfer primitives and separate global validation scale factors.
`--plot-range 5 120` reproduces the default unblinded QCDMC_norm integration
range; set it to the actual validation plot range when different. SS estimator
subtraction excludes DY; SS validation-plot factors include DY MC, as in the
supplied validation plots. Without `--unblind`, high-mass OS observations and
OS global factors remain hidden. The script opens ROOT files in READ mode,
does not refit or change templates, and writes no files.

```bash
python3 plotter_qcdseparate.py --era 2017 --variable all
python3 plotter_qcdseparate.py --era Run2 --variable dimuon_mass
python3 os_ss_comparison.py --era Run2 --blind
```

To check the MC OS/SS transfer using only the highest generated-pT bin:

```bash
python3 os_ss_comparison.py --era full --per-era --mc-only \
    --qcd-file Skim_NIsoMuon_QCD_Pt-1000_MuEnriched.root
```

The same generated-pT bin is selected in each era directory. In this example,
Run 2 uses `Pt-1000` and Run 3 uses `Pt-1000toInf`. The script also resolves
the `To` and `to` spellings for finite bins. This produces per-era
OS/SS plots with the usual constant and linear mass fits, and JSON reports
with the integrated ratios in 5--9 and 11--80 GeV, their high/low double
ratio and the weighted effective counts. The cross-era JSON and terminal
summary give the constant fits to the integrated ratios and double ratio.
Use `--era Run2` or `--era Run3` to test constancy within a run. All errors
are MC statistical only. The command reads only QCD MC.

To scan every individual QCD MuEnriched sample present in each selected era:

```bash
python3 os_ss_comparison.py --era full --scan-qcd-samples
```

The terminal table reports the four weighted OS and SS yields in 5--9 and
11--80 GeV with their stored Sumw2 statistical errors, the two OS/SS ratios,
and their double ratio. Era totals and Run-level sample totals are formed by
summing the available yields and variances before dividing. If an OS or SS
histogram is absent, its cells are marked `missing` and any available cells
from the same file are still counted. The scan compares the totals with the
merged inclusive QCD file when it is present. The Run-level sample rows show
how many eras supplied that pT bin. For complete Runs, the scan fits the era
double ratios in log space and compares the two Run-common values using
independent MC statistics. When all eight eras are available, the comparison
is repeated with the pT bins that have files in every era. This MC diagnostic
prints to the terminal.

For custom OS/SS mass bins, pass space-separated edges in GeV:

```bash
python3 os_ss_comparison.py --era full --blind --logx \
    --bin-edges 5 7 9 11 15 20 30 40 60 80
```

The first and last edges set the plot range. If supplied, `--xmin` and
`--xmax` must match those endpoints. Edges must be finite, strictly increasing
and coincide with native input histogram boundaries; bins cannot be split.
`--bin-edges` cannot be combined with `--no-variable-binning`. Omitting it
retains the existing variable binning and 5--80 GeV default range.
Custom data bins overlapping the blinded 11--80 GeV interval are hidden in
full. Ratio fits remain MC-only and use whole bins in the selected fit range
(11--80 GeV by default). Custom outputs have a `_customBins` suffix and their
ratio-fit JSON records `bin_edges`; default output names are unchanged.

## DY MC-only BJet--LightJet mass-shape comparison

This standalone plotter reads only the nominal aMC@NLO DY file
`NIsoMuon_DYJets_Inclusive.root` in each selected era. It compares the
OS POGMedium/tight BJet and LightJet `Dilepton_Mass` histograms.
It does not read collision data or produce background-estimation ROOT files.

```bash
python3 dy_mc_shape_comparison.py --era Run2+3 --logx
```

The default is Run2+3: 2016preVFP, 2016postVFP, 2017, 2018, 2022, 2022EE,
2023 and 2023BPix. Run3 contains only the 2022--2023 eras.
All era histograms are summed with their stored MC weights **before** multiplying
LightJet by `integral(BJet) / integral(LightJet)` in 11--70 GeV by default.
The default displayed and ratio-fit ranges are also 11--70 GeV, matching the
original DY reference plot.
For a restricted plot, matching defaults to its overlap with 11--80 GeV;
`--normalisation-range LOW HIGH` sets an explicit matching interval inside the
plot. There is no per-era shape normalisation or additional luminosity
rescaling. Missing era inputs cause an error.
Inputs are detached as double-precision `TH1D` histograms before era summation,
matching, rebinning and density conversion. In particular, Run-3 `TH1F` inputs
would otherwise round scaled contents at float precision and fail the strict
integral-matching check. Conversion preserves the stored bin values, Sumw2,
variable edges and underflow/overflow; the matching tolerance is unchanged.

The upper panel shows event yields per GeV and the lower panel shows
BJet / scaled LightJet. Errors are finite-MC Sumw2 errors with the matching
factor held fixed; they exclude total systematic and matching-factor uncertainties.
The default DY variable edges are **11, 13, 15, 17, 19, 22, 26, 40, 70 GeV**.
They are independent of the unchanged OS/SS binning and its 5--80 GeV range.
These are defined by `DEFAULT_MASS_BINS` in `dy_mc_shape_comparison.py`.
The script requires
PyROOT and the shared `ratio_fits.py` helper (no background-estimator imports).
Use `--bin-edges` to set the mass binning directly.

```bash
python3 dy_mc_shape_comparison.py --era Run2+3 --bin-edges 11 12 15 20 30 50 80 --logx
```

The first and last custom edges define the plot range; matching uses its
overlap with 11--80 GeV unless `--normalisation-range` is given.
All edges must coincide with input histogram boundaries. If given explicitly,
`--xmin` and `--xmax` must equal the corresponding endpoint.
Custom binning adds `_customBins` to the output filename.
`--rebin 50` instead merges 50 native bins.

Both this plotter and `os_ss_comparison.py` now fit the displayed ratio with
`y=c` (dashed) and `y=ax+b` (solid) by default. The results box has a transparent
background. Each coefficient and its symmetric error are grouped in parentheses,
for example `y = (0.993 +/- 0.004)` and
`y = (0.00973 +/- 0.002) x + (0.836 +/- 0.03)`. Chi-square/ndf is shown as
the evaluated decimal ratio, for example `1.234`, rather than `12.34/10`.
Fit lines and result text are green in both plotters. The transparent result box
contains only two lines, `Dashed: y = ..., chi2/ndf = ...` and
`Solid: y = ..., chi2/ndf = ...`, without a sample/range header. The comma
separates the fit equation from its quality statistic. DY places the box at the
bottom left of the ratio panel; OS/SS places it at the top of the ratio panel,
anchored at m=10 GeV (in log or linear x). A JSON sidecar
records the selected whole bins, coefficients, covariance and diagnostics.
Use `--ratio-fits none`, `const` or `linear` to change the displayed fits.
`--ratio-fit-range LOW HIGH` restricts them without changing the plot range,
binning or the DY integral-matching interval.
Default fit intervals are 11--70 GeV for DY and 11--80 GeV for OS/SS,
intersected with a restricted plot range. Explicit fit intervals must lie
inside the plot. OS/SS fits use **QCD MC only**, irrespective of the data
blinding option; low-mass data points stay visible and summaries are still
printed to the console. The OS/SS plot omits the integrated-ratio summaries box.
The DY plot omits the integral-matching and fixed-scale statistical-error
explanatory lines and the duplicate Light-jet scale annotation; the scale
appears only in the category legend.
The old red horizontal OS/SS reference lines are omitted; the grey unity
reference and green constant/linear fits are retained.

```bash
python3 dy_mc_shape_comparison.py --era Run2+3 --ratio-fit-range 26 70
python3 os_ss_comparison.py --era full --blind --ratio-fit-range 11 80
```

These fits use the current diagonal statistical ratio errors and a fixed
normalisation. Bin widths select whole bins; they are not x measurement errors.
Negative ratios are retained; nonpositive denominators and zero/nonfinite
errors are omitted. OS/SS fits exclude 9--11 GeV; no data ratios are fitted.
The reported chi-square is a conditional statistical
diagnostic, not a calibrated closure p-value: integral-matching correlations,
denominator non-Gaussianity and systematic uncertainties are not modelled.

`--linear-y` selects a linear y axis. `--logx` uses a logarithmic mass axis in
both panels and adds `_logx` to the output filename.

PDF and PNG are saved under `/data6/Users/joonblee/PlotMaker/plots` by default:
```text
DY_BJet_vs_LightJet_Run2+3_POGMedium_NIsoDimuon_yieldPerGeV_LightJetScaled_m11to70_varBin.{pdf,png}
```
Use `--base-dir` to change the input base and `--output-dir` to change the
plot destination. The same code supports each individual era, Run2 and Run3.
Already-stored Sumw2 arrays are retained; the plotters allocate them only when
missing, avoiding duplicate-allocation warnings without changing the errors.

## SS fit-range comparison

```bash
python3 qcd_ss_fit_range_comparison.py --era 2018
python3 qcd_ss_fit_range_comparison.py --era full
python3 qcd_ss_fit_range_comparison.py --era Run2
python3 qcd_ss_fit_range_comparison.py --era Run3

# All eight eras and three combined periods in one command:
python3 qcd_ss_fit_range_comparison.py --all-periods

# Equivalent explicit loop:
for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix Run2 Run3 Run2+3; do
    python3 qcd_ss_fit_range_comparison.py --era "$era"
done
```

`--all-periods` runs the same single-period command sequentially in separate
processes, with the supplied input, binning, fit and display options. Outputs
remain period-labelled, including Run2 and Run3. Failed periods are reported;
the batch attempts the remaining periods and exits nonzero if any fail.
Use `--plot-json ...` separately to redraw matching 5--20/30/50 results without fitting.
Older 5--80 GeV fit reports must be regenerated; changing `--xmax` or redrawing
JSON cannot turn a 5--80 GeV fit into a 5--50 GeV fit.
The figure legend has a transparent background, and the lower panel uses the
5--30 GeV nominal fit as its reference in individual and combined plots alike.
The compact legend sits at the upper right with a small inset from the frame.
The reference/functional-envelope note is inside the upper panel; there is no
canvas footer. Existing JSON files can be redrawn to apply these layout changes.
The canvas has the same square proportions and margins as the DY/OS-SS
comparison plots. Both panels use equal pixel sizes for axis titles and tick
labels, with a larger legend and no reserved bottom strip.

This diagnostic fits SS **Data - Top - Others** with the production six
functions over 5--30, 5--20 and 5--50 GeV, and overlays all three predictions
over 5--50 GeV. It uses the production bin-integrated chi-square with
`variance = variance(data) + variance(Top) + variance(Others)`;
a signed subtraction histogram is not a Poisson observation. Negative bins
are retained. This chi-square is an approximation for sparse subtracted data;
an exact count likelihood would instead model raw SS data and the nonQCD
components jointly, including their MC uncertainties.

All three fits share one grid (default effective-count target 10, base adaptive
maximum width 5 GeV). First complete ordinary adaptive binning over 5--50 GeV,
including `width >= max(0.1 GeV, 0.02 * final bin centre)`. Then, working from
low to high mass, merge whole adjacent adaptive bins while the **next adaptive
bin** has signed yield <=0, the combined yield stays **>0**, and the extra merge
respects the base width cap. This step only removes edges: no native-bin early
stop, extra protected yield-veto edge or width-floor exemption is introduced.
The **30 GeV edge is protected** and **30--50 GeV is one fixed bin**; no
20 GeV edge is forced. After all these edges are determined, inspect the last
two adaptive bins below 30 GeV. If the last bin (ending at 30 GeV) has signed
yield **>0** and the preceding bin has signed yield **<=0**, merge that pair
**once**. Otherwise keep both bins. Never merge backward across 5 GeV or into
the fixed tail. This final conditional merge and the fixed tail can exceed the
adaptive width cap. Signed yields and variances are retained without clipping,
including when the final merged yield is nonpositive.
These diagnostic rules do not change production SS or QCD-MC defaults. Refit
to apply the grid: `--plot-json` preserves saved edges. Fit ranges remain
5--20, 5--30 and 5--50 GeV.
The nominal function remains Power x Exp x Logistic; the five alternatives give
the **pointwise symmetric functional envelope**,
`nominal +/- max(abs(alternative - nominal))`. The lower edge is not clipped;
it can be negative. This band excludes fit-statistical and transfer-factor
uncertainties and is not a confidence interval. JSON also gives envelopes from
bin-integrated functions for each displayed data bin.

`full` aliases `Run2+3`: the eight data histograms and each subtraction MC
histogram are summed with their stored weights **before** fitting. No per-era
normalisation or averaging of fitted curves is performed. The script opens
only SS histograms and never writes production templates or anchors, so these
diagnostic era jobs can run independently.

Outputs are PDF, PNG and JSON under `plots/SSFitRangeComparison/` (override
`--output-dir`). Display defaults are **log x, 5--50 GeV, y >= 0.001 events/GeV**.
The legend gives chi-square/ndf as a decimal ratio. `--xmax`, `--ymin` (including
`--ymin 0`) and `--linear-x` change the viewport only. All signed data bins,
the 5--20/30/50 GeV fits and full 5--50 GeV curves/bands remain in the JSON.
Points and band edges below the displayed y minimum are outside the viewport.
The upper panel uses a logarithmic y axis for positive `--ymin`. For
`--ymin 0`, `--linthresh 0.1` controls the fallback symmetric-log mapping
`sign(y) * log10(1 + abs(y)/linthresh)`, labelled in physical events/GeV.
Graphics use PyROOT and Python scalar maths only, with no
NumPy/Matplotlib imports or BLAS operations. Display clipping affects only
the rendered points/error bars/bands;
the saved physical results and fit calculations are unchanged. `--base-dir` includes
`NIsoMuon`, as in the comparison plotters. Every required function must pass the
existing fit-validity rules for all ranges before a comparison band is drawn.
On a failed fit, diagnostics are saved in JSON and the command exits nonzero;
inspect that report and, if appropriate, increase `--fit-max-attempts`.

The lower panel uses the **5--30 GeV nominal fit as a fixed reference**.
Each curve and its functional envelope are divided pointwise by that reference;
its own nominal ratio is one, with its relative envelope drawn around one.
Black data points and their statistical errors are divided by the reference's
bin-averaged prediction from the JSON, rather than its centre-point value.
Negative data ratios are retained in the derived values. The three fits use
the same data: no independent denominator uncertainty is added in quadrature.
These are conditional comparison bands, not statistical confidence intervals.
The ratio viewport defaults to **linear 0--2**; `--ratio-min` and `--ratio-max` adjust it
without changing any prediction. Nonpositive reference values are omitted
from the ratio. All ratio values are derived from saved results, so
`--plot-json` also produces both panels without refitting or changing JSON.

A small inset at the lower left of the upper panel shows the same three curves,
functional envelopes and data over **20--50 GeV**, with a **logarithmic y axis
from ratio 1 to an automatically chosen upper bound covering the highest
functional band in that interval**. Its title is
`Ratio to 5-30, 20 < m(mumu) < 50 GeV`. Reference and Bands notes appear above it
on separate lines. A dashed box marks **20--50 GeV, ratio 0.9--1.9** in the main
ratio panel, with two connectors to the inset. The box identifies the mass
region; the inset expands its y range to show the full high-mass bands.
The box is clipped to the main viewport when custom bounds are used.
The inset shares the main x-axis scale and uses the full
saved high-mass range, independently of the main viewport's `--xmax` and ratio
bounds. Signed band endpoints are clipped only for this positive log viewport;
nonpositive data points cannot be shown on its log axis. Physical predictions,
errors and JSON remain unchanged. Use `--no-ratio-inset` to hide it and its callout.

`--ratio-scale hybrid` keeps physical ratios through **1.5 linear**, then uses
a logarithmic display above 1.5. The two sections meet continuously; tick labels
always give the original physical ratio. By default its upper bound includes
the visible functional envelopes and data error bars, rounded up to a convenient
value. `--ratio-max VALUE` sets an explicit physical bound instead. Statistical
error-bar endpoints are transformed separately; the underlying values and bands
are unchanged. For example, redraw all saved results with the hybrid axis:

```bash
python3 qcd_ss_fit_range_comparison.py --plot-json \
    plots/SSFitRangeComparison/QCD_SS_FitRangeComparison_*.json --ratio-scale hybrid
```

If JSON was saved but plotting crashed, regenerate PDF/PNG directly:

```bash
python3 qcd_ss_fit_range_comparison.py --plot-json \
    plots/SSFitRangeComparison/QCD_SS_FitRangeComparison_2022EE.json

# All saved era/combined results; shell expands the wildcard.
python3 qcd_ss_fit_range_comparison.py --plot-json \
    plots/SSFitRangeComparison/QCD_SS_FitRangeComparison_*.json
```

This mode opens no analysis input files, repeats no fits and never modifies
the JSON. It writes plots beside each input JSON by default; `--output-dir`
overrides that location. Reports with missing/failed fits are rejected.
The ROOT graphics path avoids the NumPy/Matplotlib-triggered OpenBLAS CPU-kernel
crash seen in some CMSSW environments; no BLAS CPU override is required here.

Agreement assesses fit-range stability; it does not by itself establish
high-mass closure or replace a check of the high-mass SS observations/errors.

## DY LightJet source and NF diagnostics

Scan the four individual DY MC samples (aMC@NLO and MG LO, each with
`DYJets10to50` and `DYJets`) in all eight eras:

```bash
python3 dy_lightjet_diagnostics.py --scan-dy-samples
```

Each row gives the weighted OS b-jet and OS light-jet yields in 11--80 GeV,
their ratio and its propagated MC statistical error. The merged aMC@NLO
sample provides a reference row in each era. Missing inputs and nonpositive
light-jet yields are reported in the table. Use `--era` to select eras or
`--base-dir` to point to another set of MC files.

Read existing merged histogram ROOT files to compare the DY source and NF:

```bash
set -o pipefail
mkdir -p plots
python3 -u dy_lightjet_diagnostics.py \
    --era 2016preVFP 2016postVFP 2017 2018 --mass-range 11 80 \
    2>&1 | tee plots/dy_lightjet_diagnostics_MG.log
```

The script prints OS LightJet Data, QCD/Top/Others subtraction, current and
stored signed LightJet sources, saved DYDD, aMC@NLO/MG LO NF inputs and errors,
stored/current consistency checks, MG/aMC ratios and an alternative MG-scaled
DYDD yield using the same stored source. It reads `DYAux/NF_aMC`, `NF_MG`,
`NFInputs_aMC`, `NFInputs_MG` and `LightJetSource`; missing metadata are reported.
The default MC files are `NIsoMuon_DYJets_Inclusive.root` and
`NIsoMuon_DYJets_MG_Inclusive.root`, overridable with `--dy-amc-file` and
`--dy-mg-file`. It never reads event trees or modifies ROOT outputs.

With several eras in one invocation it also prints pooled `sum(B)/sum(L)` and
inverse-variance log-fit common NF diagnostics. These assume a common NF and
independent finite-MC errors; they do not change the production method.
Era jobs can run in parallel with distinct log files, but the cross-era summary
requires all requested eras in one invocation.

Default luminosities reproduce the diagnostic comparison denominators
19.52/16.81/41.48/59.83 fb^-1; they do not certify dataset coverage or rescale
stored inputs. Use `--lumi ERA=VALUE` for the actual input luminosity when needed.
Errors exclude luminosity, generator modelling and other systematic effects.
The stored DYDD histogram errors contain LightJetStat only; NFStat is printed
separately. The script inspects the OS LightJet control region and DY MC/template
objects, without reading OS BJet Data observations.

## DY plot axes and output summary

In `dy_bkg_estimation.py`, `--logx` selects logarithmic mass axes in both
panels of closure (including signal-injected closure) and mass validation plots.
Use `--tf-logx` independently for the parameter axes of TF extraction plots
with `--method tf`. The previous TF-only use of `--logx` is replaced by
`--tf-logx`.

```bash
python3 dy_bkg_estimation.py --era Run2+3 --blind --logx
python3 dy_bkg_estimation.py --era Run2+3 --method tf --blind --logx --tf-logx
```

Closure mass plots default to 11--80 GeV. Explicit `--xmin`/`--xmax`
override the displayed bounds; mass validation defaults remain 5--150 GeV.
With `--blind`, the data-overlay closure ratio panel shows
b-jet DY MC / scaled light-jet DY MC and scaled background-subtracted light-jet
data / scaled light-jet DY MC. The B-jet data stay blinded. Unblinded and
signal-injection closure ratios retain their existing definitions.

Created ROOT and PDF paths are listed together at the end of a successful run.
Per-PDF save messages are suppressed; warnings and errors remain visible.

## Getting script-specific help

Most Python scripts intentionally print their detailed usage when run with no arguments or with `--help`.

```bash
python3 dy_bkg_estimation.py
python3 qcd_bkg_estimation.py
python3 plotter.py
python3 id_eff.py
python3 trig_eff.py
python3 sigFit.py --help
```

Run these scripts inside an environment with PyROOT/ROOT available and with access to the analysis ROOT files under the configured server paths.

## Development rule of thumb

When modifying this repository, preserve the physics behaviour first and refactor second.  A small explicit change that keeps histogram names, region definitions, normalisations, fit ranges, blinding, and output conventions intact is preferred to a broad cleanup that silently changes the analysis.




### Linear DY closure shape for the in-situ workflow

NF production now saves `DYAux/ClosureLinearMetadata` and signed pre-NF
`ClosureLinearSourceUp/Down` in `NIsoMuon_DYJets_est.root`. Nominal central
contents, source Sumw2 and NF are unchanged. The adopted modelling trend is
`R(m)=0.00583*m/GeV+0.9038` from the Run2+3 comparison fit over 11--70 GeV;
its use up to 80 GeV is an extrapolation. It defines a modelling variation,
not a fit-statistical confidence band. The protocol is shared with
higgs_combine/NIsoMuon/dy_closure_shape.py and must match exactly.

Update both repositories, then regenerate **individual-era** inputs:

```bash
for era in 2016preVFP 2016postVFP 2017 2018 2022 2022EE 2023 2023BPix; do
    python3 dy_bkg_estimation.py --era "$era" --blind
done
```

The existing nominal source remains signed. Shape inputs have zero histogram
errors because source statistics are already propagated separately. Consumers
check the stored configuration, source hash and weighted-bin contents, so old
or stale inputs cannot silently omit this uncertainty. The new input-generation
step does not write production SR observations or change blinding.

Strict DY-only validation (no other background or OS observation inputs):

```bash
python3 plotter.py --era Run2+3 --variable dimuon_mass --blind \
    --xmin 11 --xmax 80 --dy-shape-model linear --strict --audit-dy-shape
```

This saves `plots/DYClosureLinearAudit_Run2+3.json`. To draw the normal background
plot with the new **DY** prefit uncertainty treatment:

```bash
python3 plotter.py --era Run2+3 --variable dimuon_mass --blind \
    --xmin 11 --xmax 80 --uncertainty syst+stat \
    --dy-shape-model linear --dy-norm-prior 1.5 --strict
```

The opt-in plot mode uses a common linear shape variation across all eras,
normalises each era's signed display templates over the full 11--80 GeV range,
and replaces legacy DY NFStat/NFModel with an independent per-era lnN 1.5.
Source errors remain once; other processes' uncertainties remain unchanged.
Display edges must span exactly 11--80; nominal signed plotting contents remain
unchanged. This is a prefit DY uncertainty view, not an in-situ post-fit plot.
For fit inputs, higgs_combine integrates signed sources over its own final bins,
retains its physical-boundary/zero-source treatment and renormalises the Up/Down
shapes there. Its common nuisance is yield-preserving at intermediate values
as well. Plot and fit binning therefore need not give identical variation values
when their handling of nonpositive integrated source bins differs.

Use `full_spectrum_fit.py --dy-shape-model linear` in higgs_combine/NIsoMuon
with a fresh Condor batch; retain `--norm-prior 1.5`. Do not simultaneously add
`--dy-shape-uncertainty 0.30`, which is a separate independent-bin study.
The fit writes a compiled-workspace `dy_shape_audit.json` before B/S+B fits and
reports the shape parameter and its DY-normalisation correlations afterwards.
The existing plotter mode (`--dy-shape-model none`, default) remains available.


### Review diagnostics: SS MC, fit-range stability and MC TF central values

`qcd_bkg_estimation.py --mode qcd-mc --mc-sign SS` selects the same-sign
QCD MC histogram. OS stays the default. SS includes 9--11 GeV, matching the
SS-data fit; OS keeps its resonance veto. Output filenames include `-SS`.
For closure with the SS-data objective/regularisation unchanged:

```bash
python3 qcd_bkg_estimation.py --mode qcd-mc --mc-sign SS --era Run2+3 \
  --mc-fit-range 5 30 --mc-plot-range 5 80 --fit-objective chi2 \
  --power-exp-n-soft-width 0
```

Explicit `--fit-objective log-chi2` is supported too, with its existing
weighted-likelihood prefit. Omit the zero-width override to retain the usual
MC soft exponent constraint. These diagnostics never write production SS
anchors or ROOT templates, so different eras/combined periods can run in
parallel. In SS MC initial-only mode, missing stored SS anchors fall back
to the existing generic multistart seeds; explicit SS-derived constraints
still require an anchor. JSON contains held-out bin MC-stat pulls, maximum absolute local
pull, held-out chi2/nBin and an 11--80 GeV residual sum (including training
bins). They use MC Sumw2 alone; no fit covariance or calibrated p-value is
claimed. They are distinct from fit-range stability tests on SS data.

```bash
python3 qcd_ss_fit_range_comparison.py --all-periods
```

This now compares upper edges 20, 30, 40 and 50 GeV. The display grid retains
one 30--50 GeV bin. Fit-only 20/40 GeV boundaries are rebuilt from native
histograms and obey the same minimum-width floor, preventing events above a
fit limit from leaking into the fit. The 5--30 reference and 5--50 fits
retain their original grid; only ranges needing a new boundary rebuild it.
Old three-range saved JSON remains
replottable, without refitting or rewriting it.

Each new run also saves `*_signal_windows.csv` and
`*_signal_windows_<WINDOW_ERA>.pdf/.png`. The CSV lists absolute nominal SS
yield, absolute integrated functional envelope, nominal/5--30 nominal,
envelope/5--30 envelope and relative envelope for all 13 signal masses.
Plots show the nominal ratio and relative envelope versus signal mass.
The envelope integrates the pointwise maximum absolute difference, which
can differ from the maximum of function integrals. This is before OS transfer
and excludes fit-statistical uncertainty. Default maximum quadrature step:
0.02 GeV; halve `--window-integration-step` for a convergence check.

Window boundaries use +/-5 sigma from the bundled
`data/signal_resolution_coefficients.json` snapshot of higgs_combine
18711487868b6d290e01f49b3a265438c875dbdb, clipped to 11--80 GeV and snapped
outwards to native source edges. Override `--resolution-map PATH`,
`--window-masses 12,30,70` or `--window-nsigma 5` explicitly if needed.
Combined fits integrate the stacked spectrum in **each era's window**;
these are diagnostic integrals, not the sum of era-local production SR
yields. Actual joint-fit SR predictions remain era-local before combination.

```bash
python3 qcd_bkg_estimation.py --mode ss-data --era Run2+3 \
  --validate-qcd-double-ratio
```

MC-only validation now adds low/high MC OS/SS central ratios and Sumw2
errors to the log and `QCDDoubleRatioValidation_Run2.csv` / `Run3.csv`.
These ratios, the era double ratio, and the fitted common double ratio are
separate columns. No SS-data production fit is run by this command.

## NPS-26-009 jet veto map review

Check out `nps26009-jme-review` in SKFlatAnalyzer, SKNanoAnalyzer and SKPlotMaker.
Run each producer from its checkout in its normal production environment. The
review uses pre-skim inputs so that the veto-off sample includes events removed
by the nominal map. To inspect the submissions first, append `--dry-run`.

```bash
# Run 2, in SKFlatAnalyzer (run.sh builds the analyser)
source setup.sh
bash run.sh --era Run2 --jme-review

# Run 3, in SKNanoAnalyzer in the Nano environment
source setup.sh
./scripts/build.sh
bash run.sh --era Run3 --jme-review
```

Wait for the per-sample merges from both launchers. In SKPlotMaker use Python
with uproot, NumPy and PyROOT. Supply the sample lists from
those checkouts. The example assumes sibling directories named SKFlatAnalyzer
and SKNanoAnalyzer_v13. Change the two paths if your directories differ.

```bash
BASE="/data6/Users/$USER/SKOutput/Run2UL_v3_Run3_v13/NIsoMuon"
FLAT=../SKFlatAnalyzer
NANO=../SKNanoAnalyzer_v13
python3 jet_veto_review.py --era Run2 --base "$BASE" \
  --flat-samples "$FLAT/SampleLists/Run2mc.txt" --out jet_veto_review_Run2
python3 jet_veto_review.py --era Run3 --skim --base "$BASE" \
  --nano-samples "$NANO/SampleLists/Run3mc.txt" --out jet_veto_review_Run3
```

The script expects the per-sample files in `--base/JMEReview/<era>/`. It
checks the expected data periods and nominal MC aliases before writing results.
Pass `--skim` when the merged files have the `Skim_NIsoMuon_` prefix.
A Run selection sums its four eras before writing tables and plots. For a
single era use, for example, `--era 2022EE` with `--nano-samples`. The
`all` selection retains per-era outputs. Use a separate output directory
for each selection.

| Output | How to read it |
|---|---|
| `eta_phi_<era>.pdf` | Each page shows the selected dimuon or tag jet before and after the map for 11 < m(μμ) < 80 GeV. The light-jet CR has only a dimuon jet. The SS b-jet CR shows both jets. The OS b-jet pages use simulation only. Each row shares its colour scale across map choices. |
| `yields.csv` | Select `sample=TOTAL`, `state=on`, `reference=off`. The fractional change is (on − off)/off. Multiply by 100 for percent. Each row also gives raw counts, weighted yield and its statistical uncertainty. The on/off samples are paired. The `stat` column is the single-state uncertainty. The separate data-period and MC-sample rows are already included in TOTAL. |
| `probe_fractions.csv` | The denominator is the selected pre-veto dimuon jets. The three numerators count eligible current probes, axes in the nominal masked region, and jets satisfying both. Select `weighting=raw` for observed counts. MC includes both raw and signed-weight fractions. A zero denominator leaves the fraction empty. |
| `decisions.csv` | Raw counts after the nominal noise filters and analysis trigger, before dimuon selection. In 2016 a positive decision means at least one jet was removed. In Run 3 it means the entire event was vetoed. `current_only + alternative_only` counts events where the two decisions differ. MC TOTAL counts simulated events from the submitted files without luminosity weighting. |
| `migrations_2016.csv` | For each category, numbers passing the current key only, the alternative key only, or both with identical/changed selected jets (dimuon jet and tag jet where applicable). Events failing both selections are outside this table. |

In 2016, `on` uses `jetvetomap` and `all` uses `jetvetomap_all`, with
the same jet-removal criteria and an independent candidate selection.
In Run 3, `on` uses the production tight ID and reconstructed-muon overlap
removal, and `recommended` uses tightLepVeto ID without that overlap veto.
Both apply the same pT, eta and electromagnetic-fraction cuts and the same map.
The alternative rows of the yield table include comparisons to both off and on.
For Run 2 the alternative uses the 2016 alternative key and the nominal 2017
and 2018 results. The Run 2 decision and migration tables cover only the two
2016 eras, as indicated in `covered_eras`.

MC maps use the nominal analyser event weights and the active backgrounds in
the supplied lists. The launchers select the NLO DY samples and nominal TTLL.
They exclude the alternative DY generator and TTLL extension. These plots use
simulated backgrounds for detector validation. Production data-driven DY and
QCD templates enter the likelihood separately.

The standalone jet-fraction study writes the same four dimuon-jet variables
without requiring JMEReview files. The PDF and bin-by-bin data/MC CSV use the
same summed contents and statistical uncertainties. Each fraction has a lower Data/MC
panel with a hatched MC statistical band. Triangles mark ratios above the displayed
range. Bins with nonpositive MC are omitted from the ratio.

```bash
python3 plot_jet_fraction_study.py --era Run2 --base "$BASE" \
  --flat-samples "$FLAT/SampleLists/Run2mc.txt"
python3 plot_jet_fraction_study.py --era Run3 --base "$BASE" \
  --nano-samples "$NANO/SampleLists/Run3mc.txt"
```

The DY-only veto ratio can also be drawn from the pooled mass-bin CSV.

```bash
python3 collect_jetveto_cutflow.py --study dy --era Run2 --base "$BASE" --out dy_veto_Run2
python3 plot_jetveto_map_ratio.py --era Run2 --csv dy_veto_Run2/dy_veto_mass_bins.csv \
  --output dy_veto_Run2/dy_veto_ratio.pdf
```

### ECAL filtering, signal efficiency and Run 3 JES cross-check

Use the updated `nps26009-jme-review` branch in all three checkouts. Build each analyser in its usual environment. The Run 3 muon file lists in the NPS and upstream B2G configurations match in all 17 data blocks. Table 4 of AN-25-154 v15 identifies their 22Sep2023 MiniAOD re-reconstruction. SKNano propagates the parent sample's `miniAODReconstruction` field to both skimmed and pre-skim NIsoMuon jobs. A new prompt production should declare `PromptReco`; a per-period dictionary is supported when the reconstruction changes within a primary dataset. Process different reconstructions as separate input blocks.

The updated NIsoMuon selection requires the stored ECAL bad-calibration flag for Run 3 MC and ReReco data. For PromptReco data in runs 362433–367144 inclusive it substitutes the data-only PUPPI MET and AK4-jet veto. It uses the stored NanoAOD jet pT, the absolute wrapped azimuthal separation and all AK4 jets independently of jet ID. Other PromptReco runs use the stored flag.

For signal noise-filter efficiency, submit one dedicated pre-skim job set per Run. These jobs count signal events just before and after the actual NIsoMuon filter, before the trigger or candidate selection. They select all generated pT slices at 12, 40 and 70 GeV.

```bash
# From the Run 2 SKFlatAnalyzer checkout
bash run.sh --era Run2 --noise-filter-eff
# From the Run 3 SKNanoAnalyzer checkout
bash run.sh --era Run3 --noise-filter-eff

# From SKPlotMaker after per-sample merges; use the actual checkout locations
BASE="/data6/Users/$USER/SKOutput/Run2UL_v3_Run3_v13/NIsoMuon"
FLAT=../SKFlatAnalyzer
NANO=../SKNanoAnalyzer_v13
python3 collect_jetveto_cutflow.py --study noise-filter --era Run2 --base "$BASE" \
  --signal-list "$FLAT/SampleLists/Run2signal.txt" --out noise_Run2
python3 collect_jetveto_cutflow.py --study noise-filter --era Run3 --base "$BASE" \
  --signal-list "$NANO/SampleLists/Run3signal.txt" --out noise_Run3
```

In each `signal_noise_filter_efficiency.csv`, `TOTAL` reports N_pass / N_before for the generated event mixture at each mass, with a 68.3% Wilson interval. The Run-level results pool the before and passing counts across the four eras, and the accompanying `signal_noise_filter_inefficiency_<era>.pdf` shows the inefficiency in percent, with the transformed intervals. The raw slice counts are also retained. Pass `--skim` if the noise-filter inputs are merged skim jobs. The counting starts after the generator filter. This measurement includes the flags actually used by each analyser.

The JES diagnostic runs the two prescriptions on the same Run 3 simulated events and records their full OS b-jet dimuon mass spectra, after the same updated noise selection. Both prescriptions use the original nominal calibration and smearing. It follows the normal RunSyst skim and sample lists. Normal RunSyst jobs retain their configured JES source.

```bash
# In SKNanoAnalyzer, when comparing the source product with official Total
bash run.sh --era Run3 --jes-total-check
# In SKPlotMaker after merges
python3 collect_jes_source_check.py --era Run3 --base "$BASE" \
  --sample-lists "$NANO/SampleLists" --out jes_source_check_Run3.csv
```

The Run 3 CSV sums the signed weighted yields of all four eras for each sample over 11–80 GeV and three subranges. The PDF shows the full-window differences relative to the nominal yield for ttbar,
single top and minor backgrounds, and combines signal pT slices at each mass.
The companion `*_grouped.csv` gives these sums for all four windows. The
independently normalised TTLL extension is retained in the per-sample CSV and
excluded from the grouped ttbar yield. The `all` selection retains per-era results. The columns `delta_up` and `delta_down` give official Total minus source product. The native `JESTotalCheck` ROOT files store the official variations in `_Syst_JetEnUp/Down`, the source-product variations in `_Syst_SourceProductUp/Down` and the common nominal spectrum at the standard path. Use the original fit binning for a fit-level comparison. The diagnostic has its own output directory.

For the certified run ranges, read the `LuminosityBlocks` metadata of the pre-skim muon data and intersect it with the actual certified masks. For a production using only a subset, pass `--processed-files <list>` with the exact processed original file paths, one per line. Without that option the result covers the full configured manifests.

```bash
python3 run3_data_coverage.py --data "$NANO/data/Run3_v13_Run2_v9" \
  --golden-2022 "$GOLDEN22" --golden-2023 "$GOLDEN23" --out run3_data_coverage.csv
```

Set `GOLDEN22` and `GOLDEN23` to the applied certification JSON files. The first/last run and the complete discrete run list are reported separately for each era.
