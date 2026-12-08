# Ratio trajectory sampling

Optional analysis module for the Cytoflow Jupyter Notebook API 0.5.0 release. It
answers two questions the main workflow does not:

* **Which marker ratio is best for this system?** (`ratio_profile.py`)
* **What does a system do at a stated ratio?** (`trajectory_sampling.py`)

and draws the two published figure panels built on those answers
(`figure2_trajectory_panel.py`, `figure4_trajectory_panel.py`).

**Start with `notebooks/05_cytoflow_trajectory_sampling.ipynb`**, which walks the whole
path on one run and writes the config the scripts below use. The scripts are the same
code with a command-line front end, for batches and for reproducing a figure.

Run the main workflow first. Everything here reads a finished analysis directory;
nothing here gates, compensates or re-runs Notebook 02.

`METHODS_trajectory_sampling.md` is the manuscript methods text for these analyses
and is the authority on what the numbers mean. This README is about running the code.

## What a trajectory is

Both marker axes are logarithmic, so the cells at one fixed marker ratio form a
diagonal of the bin grid. For a bin at indices (i, j) on the x and y marker axes,

    log10(ratio y:x) = w * (j - i) - c

with `w` the bin width in decades and `c` the two-colour calibration offset. A target
ratio is snapped to the nearest diagonal, so the grid resolves a ratio only to
± w/2, and every output names the diagonal actually used. The trajectory's value is
the largest bin on that diagonal.

## Files

| file | what it does |
|---|---|
| `trajectory_sampling.py` | the core. Loads a run's bins, scores diagonals, returns the peak bin. Library and CLI. |
| `two_colour_calibration.py` | the offset `c` from a 1:1 control, by ODR in logicle space. Library and CLI. |
| `ratio_profile.py` | ratio × dose profile on single cells, WLS dose adjustment, the fitted optimum, and across-replicate statistics. Writes `summary.json`. |
| `figure2_trajectory_panel.py` | the logicle-axes panel: illustration of what a trajectory samples, plus every system read at every trajectory. |
| `figure4_trajectory_panel.py` | the log-axes panel: same idea, pooled estimator, calibration on by default. |
| `rebin_finished_run.py` | second input backend, copied unchanged from the analysis repository. Bins a finished run's saved events at any width. |
| `ratio_slice_from_fit.py` | named ratio slices on two markers, with escaper fraction and bimodality per slice. A different question from the rest of this folder — see below. |
| `config_template.json` | a configuration skeleton with placeholder paths. Copy it, fill in the roots, delete what you do not use. |

The notebook that drives all of this is `notebooks/05_cytoflow_trajectory_sampling.ipynb`
in the release, beside notebooks 01–04.

## Install

No installation. Put this folder inside the release, beside
`cytoflow_analysis_functions.py`, and run the scripts with the release's own
environment (`environment.yml`). `two_colour_calibration.py` reaches one directory up
to import the release's embedded source, which is where the ODR fit, the LOF filter
and the density-equalised downsampler come from — so the offset computed here is the
same number the main workflow's `process_two_color_controls` produces.

Adding this folder does not invalidate `SHA256SUMS`, which covers the release's own
files; it does not cover these.

## Two input backends

**`heatmap_inputs`** (default) reads `<run>/heatmap_inputs/data/processed_responses.csv`
and its manifest — the exact table the heatmap renders, with that run's own event
floor already applied. A trajectory value can then be pointed at on a rendered panel.
It requires `prepare_heatmap_inputs` to have been run, and it fixes the grid at
whatever width that export used.

**`rebin`** reads the run's saved per-event parquet through `rebin_finished_run` and
bins it on the spot, at any width. Use it for a run that was never exported for
heatmaps, or for a width the run was never rendered at. `edge_count` E gives a bin
width of 4/(E−1) decades over 10³–10⁷: 17 edges is 0.25 decade, 9 edges is 0.5.

Set `"source": "rebin"` in the config. Both backends produce the same object, so
everything downstream is identical.

## Two estimators

They are not interchangeable and the choice is recorded in every output table.

**`paired`** — a bin's value is the geometric mean of the per-replicate paired fold
changes, i.e. `2 ** mean(log2 fold change)`, which is exactly what the heatmap draws.
A bin counts only when every biological replicate contributed a valid fold change.
This is the Figure 2 estimator and the one described in METHODS §5.

**`pooled`** — a bin's value is the ratio of the replicate-averaged linear responses.
This pools before dividing instead of averaging paired ratios. It is the Figure 4
estimator. On thin bins the two differ by tens of percent.

Replicates are averaged **within** a bin before the maximum is taken, in both. Letting
each replicate pick its own best bin and averaging those gives a number belonging to
no single bin, and moves results in both directions — for CasE, 81× versus 87× on one
trajectory and 25.9× versus 20.8× on another.

## Which ratio tool to use

Three analyses in this release score marker ratios, and they start from different
places. Picking the wrong one gives a number that looks fine and answers a question
you did not ask.

| your situation | use |
|---|---|
| You **designed** the ratios — a titration where each tube is y at 3×, z at 1×, as in the NOR and NAND gates. Three markers. | `../optional_cotransfection_ratio_scan/`, which runs the release's own `cytoflow_cotransfection` stage on a finished run |
| Ratios are **stochastic** (a poly-transfection), and you want a few named slices — 1:5, 1:1, 5:1 — with the shape of the output distribution in each: escaper fraction, bimodality coefficient, fold change. | `ratio_slice_from_fit.py` |
| Ratios are **stochastic**, and you want the best ratio found for you, read off the same bin grid the heatmaps render. | `trajectory_sampling.py` and the rest of this folder |

The second and third are not rivals. `ratio_slice_from_fit` keeps single cells and
describes the distribution inside a band of fixed half-width, which is how you see an
escaper population. The trajectory code reduces to one value per bin first, which is
what makes a number traceable to a rendered panel but also what hides the shape.

### ratio_slice_from_fit

It wants a fitted slope rather than an offset, and the calibration module in this
folder already produces it — `equimolar_offset` returns `(offset, slope)`, and that
slope is exactly the `fitted_slope` argument:

```python
from two_colour_calibration import equimolar_offset
from ratio_slice_from_fit import run_ratio_slice_from_fit

_, fitted_slope = equimolar_offset(RUN_DIR, 'PB450-A', 'APC-A750-A',
                                   control='controls_tube5')
result = run_ratio_slice_from_fit(
    output_folder=OUTPUT_PATH,
    clean_data_path=RUN_DIR / 'notebook_analysis' / 'clean_data',
    sample_metadata=metadata,          # columns: sample_name, experiment, control
    binning_channels=('PB450-A', 'APC-A750-A'),
    response_channel='FITC-A',
    fitted_slope=fitted_slope,
    calibration_label='pseudoUTP',
)
```

The channel order matters and is easy to get backwards: `fitted_slope` is
`binning_channels[1] / binning_channels[0]`, and `equimolar_offset(numerator,
denominator)` returns the slope in that same sense, so pass the two channels in the
same order to both. The reference it subtracts is `log10(slope)`, which is `-c` in
this folder's notation — the two modules agree to the last digit.

`sample_metadata` is a DataFrame with one row per biological replicate and columns
`sample_name`, `experiment`, `control`, the last two naming the FCS files whose
`*_clean_data.xlsx` workbooks Notebook 02 wrote.

## Three markers

A ratio trajectory lives on a plane, so a third marker has to be dealt with
explicitly. Collapsing it averages a fold change across doses of a marker you did not
choose to vary, which produces a plausible-looking number that means nothing. Both
backends refuse a three-marker run rather than guess.

**If the ratios were designed** — a titration series where you chose the y:x and z:x
ratios, as in the NOR and NAND gate experiments — this module is the wrong tool. Use
`../optional_cotransfection_ratio_scan/`, or `notebooks/06_...ipynb`. It takes x as
the reference axis and a ratio design table per axis, slices cells along a fitted
line in three dimensions using the two-colour slopes, and scores each (y_ratio,
z_ratio) design against its control.

**If the spread is stochastic** and you want the trajectory read off the bin grid the
way the rendered heatmap panels show it, hold the third marker at one level, analyse
that plane, then repeat across levels and read the trend:

```bash
python trajectory_sampling.py RUN_DIR --source rebin --contrast-group GROUP --slice-channel PB450-A --list-slices
```

```bash
python trajectory_sampling.py RUN_DIR --source rebin --contrast-group GROUP --x-channel ECD-A --y-channel APC-A750-A --slice-channel PB450-A --slice-bin 7 --scan
```

The slicing axis is usually binned more coarsely than the two plotted axes
(`--slice-edge-count`), because it is a dose level being held rather than a ratio
being resolved. The trend across levels is itself the result: whether the optimum
moves with the third marker's dose, or only the strength does.

## Two filters, applied asymmetrically

`min_depth` drops a bin unless its **thinnest** member — across both conditions and
all replicates — holds that many events. A fold change built on 400 control events
and 6 experiment events is not a measurement.

`max_cv` drops a bin whose replicates disagree by more than that standard deviation of
log fold change. It is **on when searching for an optimum and off when reading a ratio
chosen elsewhere**: a noisy thin bin must not be allowed to *win* a search, but once a
ratio is fixed every system is read at it on equal terms and the spread is a result,
not a disqualification. `find_optimum` defaults it on; `peak_on_diagonal` defaults it
off.

## Calibration: when to apply it

A ratio read off the marker axes is an *intensity* ratio. The offset `c` converts it
to molar by absorbing the difference in detected signal per molecule between the two
fluorophores. Whether to apply it is a scientific choice, not a default:

* **Within one experiment**, where each arm has its own chemistry-matched two-colour
  control, apply it — the arms are then on a common molar axis. `ratio_profile.py` and
  `figure4_trajectory_panel.py` default to applying it.
* **Between experiments**, do not. A control tube carries the same preparation
  variability as any other tube; within one experiment we measured 0.26 decades of
  marker-ratio difference between an experiment and its own control at identical
  chemistry and mix. `trajectory_sampling.py` and `figure2_trajectory_panel.py`
  therefore default to raw intensity ratios, which also keeps a trajectory traceable
  on the rendered heatmap.

Check a new control tube with `--median-check`: the ODR estimate and the independent
median estimate agreed to within 0.014 decades on the three systems in the manuscript.

## What it needs from a finished run

| path | written by | needed for |
|---|---|---|
| `metadata/experiment.yaml` | metadata finalization | channel names and bin tuple order |
| `metadata/comparisons.csv` | metadata finalization | pairing experiment to control by replicate |
| `metadata/samples.csv` | metadata finalization | finding the control tubes |
| `notebook_analysis/events/preprocessed/*.parquet` | Notebook 02 | `source: rebin`, and the panel's scatter cloud |
| `notebook_analysis/gating/logicle_parameters.json` | Notebook 02 | inverting the response, panel A's axes |
| `notebook_analysis/clean_data/*_clean_data.xlsx` | Notebook 02 | the two-colour calibration fit |
| `heatmap_inputs/` | `prepare_heatmap_inputs` / Notebook 04 | `source: heatmap_inputs` only |

Two things your input form has to contain for the full workflow: an untransfected
sample whose id ends in `controls_ntf`, used to set the positivity cuts in
`ratio_profile.py`, and a 1:1 two-colour control tube if you want calibration. Three
biological replicates per contrast group is what the statistics assume.

## Running it

Look at a run you have not analysed before — this loads no events and tells you the
channels, contrast groups, controls and available backends:

```bash
python trajectory_sampling.py RUN_DIR --describe
```

Measure the offset for a run:

```bash
python two_colour_calibration.py RUN_DIR --numerator PB450-A --denominator APC-A750-A --median-check
```

Score one run at named ratios, or scan every diagonal. These read the prepared
heatmap table by default:

```bash
python trajectory_sampling.py RUN_DIR --ratio 1:4 --ratio 32:1
```

```bash
python trajectory_sampling.py RUN_DIR --scan --csv profile.csv
```

For a run that was never exported for heatmaps, bin it on the spot instead:

```bash
python trajectory_sampling.py RUN_DIR --source rebin --contrast-group GROUP --edge-count 9 --y-channel PB450-A --x-channel APC-A750-A --scan
```

Fit each system's optimum from single cells:

```bash
python ratio_profile.py --config my_config.json --output ratio_profile_output
```

Build the panels:

```bash
python figure2_trajectory_panel.py --config my_config.json --output figure2_panel
```

```bash
python figure4_trajectory_panel.py --config my_config.json --output figure4_panel
```

`figure2_trajectory_panel.py` takes `--summary ratio_profile_output/summary.json` to
use the fitted single-cell optima instead of letting each system pick its own best
diagonal off the bins.

## Configuration

One JSON file per figure, copied from `config_template.json`. Roots may be absolute,
`~`-relative, or relative to the config file — relative roots are the portable
choice if the config is going into version control. No configuration for the
manuscript's own runs is included here, because those paths are specific to the
machine the analysis was done on. Keys:

| key | meaning |
|---|---|
| `source` | `heatmap_inputs` or `rebin` |
| `edge_count` | bin edges, for `rebin`; 17 = 0.25 decade, 9 = 0.5 |
| `numerator`, `denominator` | the ratio is numerator : denominator; y and x of the panels |
| `response` | output channel |
| `direction` | `reference_over_sample` (suppression) or `sample_over_reference` (activation) |
| `min_depth`, `max_cv` | the two filters above |
| `calibrate` | apply the two-colour offset |
| `ratio_step`, `dose_step`, `min_cells`, `min_profile_cells`, `reference_dose_bin`, `percentile_band`, `positivity_multiplier` | `ratio_profile.py` settings; see its docstring |
| `systems[]` | `name`, `root`, `contrast_group`, and optionally `inputs`, `control`, `calibration_root`, `max_decade`, `colour`, `pinned_ratio`, `defines_ratio` |
| `panel` | figure geometry, labels, which run supplies the scatter cloud |

`pinned_ratio` fixes a trajectory by hand, which is the honest thing to do when the
fitted optimum moves with an analysis choice; pinned systems are named under the
panel. `defines_ratio: false` marks a system that is flat — a surface with no response
has no optimum, so it contributes no trajectory of its own and is read at the ratios
the working systems set, which is where its flatness is the point. `calibration_root`
lets one run borrow another's control, for the case where two runs must share one
offset so the difference between them carries no calibration component; the cost is
that the absolute ratio inherits the lending day's channel balance.

Colour carries exactly one thing in each panel: the **ratio group** in panel A and the
**system** in panel B. The band colours come from a separate palette and are never
taken from the bar colours.

## Known limitation

The trajectory value is a maximum over bins, so it grows with the number of bins
sampled. Halving the bin width in one dataset raised an observed peak from 7.97× to
9.46×; at constant cells per bin it plateaued near 0.25 decades, which says the gain
from 0.5 to 0.25 is resolution and further subdivision is selection of the upper tail.
Values are comparable only between runs binned the same way. Always report the grid
alongside the number; every output table and figure filename records it.

The bin-width sensitivity analysis behind that statement (METHODS §7) is not part of
this module.

## Verified against the published figures

| check | result |
|---|---|
| Figure 2 D/E, five systems, `rebin` at 0.25 decade | all ten bars exact: 92.1 / 22.3 / 22.1 / 1.2 / 1.0 at 1:3.2 and 20.2 / 55.3 / 47.5 / 1.1 / 1.2 at 5.6:1, same winning bins |
| earlier three-system Figure 2, `heatmap_inputs` at 0.5 decade | all nine bars exact, same winning bins, same event counts |
| two-colour offsets | −0.059 / +0.165 / +0.070 decades, matching METHODS §8; median cross-check 0.0142 apart |
| fitted optima and peak fold changes | identical to `ratio_slice_case_systems_top100/summary.json` to floating-point noise |
| Figure 4 | the code path runs and reproduces the published winning bin and all three replicates for one of its four cells; the rest cannot be diffed because the heatmap-input export those numbers were taken from has since been regenerated under different folder names |
