# Ratio trajectory sampling

Optional analysis module for the Cytoflow Jupyter Notebook API 0.5.0 release. Point it
at **your own finished Notebook 02 run** and it answers two questions the main workflow
does not:

* **Which marker ratio works best for this system?**
* **How strong is each system at a stated ratio?**

and draws a panel comparing systems at those ratios.

**Start with `notebooks/05_cytoflow_trajectory_sampling.ipynb`.** It walks one run
through every step and writes the config that `trajectory_panel.py` takes on the
command line, for batches, for combining runs, and for rebuilding a figure.

## What it needs from your run

Only what Notebook 02 already wrote:

| path | used for |
|---|---|
| `metadata/experiment.yaml` | input and response channels, the bin grid |
| `metadata/comparisons.csv` | EXP/CTRL pairs, biological replicates, effect direction (unresolved rows are skipped) |
| `metadata/samples.csv`, `metadata/controls.csv` | finding the two-colour and untransfected controls |
| `notebook_analysis/events/preprocessed/*.parquet` | the cells that get binned |
| `notebook_analysis/gating/logicle_parameters.json` | the response's logicle; the scatter's axes |
| `notebook_analysis/clean_data/*_clean_data.xlsx` | the two-colour calibration fit (only if you calibrate) |

Nothing has to be exported first, and no channel, tube or sample name is assumed.
Three biological replicates per contrast group is what the statistics expect; fewer
still runs, with zero spread.

## How the numbers are made

**Bins.** Cells are binned exactly as the pipeline bins them: compensated linear values
on edges `[0] + 10**linspace(lo, hi, edge_count)` taken from the run's
`experiment.yaml` (so by default the same grid as the run's heatmaps), negatives folded
into bin 1, response = mean of the logicle response inverted to linear. Bin 1 (below
10^lo, and all negatives) is never used: near-zero markers give arbitrary fold changes.

**Fold change per bin.** For each biological replicate pair, CTRL/EXP for suppression or
EXP/CTRL for activation, from that pair's `effect_direction`. A bin counts only when
every pair has both members present with a positive response. Its value is the
geometric mean over replicates, `exp(mean(ln FC))`, which is what the heatmap draws.

**Trajectories.** Both axes are logarithmic, so the cells at one ratio
numerator:denominator lie on a diagonal of the grid. Diagonal k holds the bins with
`numerator_bin - denominator_bin = k`; its raw log10 ratio is `k * w` (w = bin width in
decades). A trajectory's value is its **largest bin**. A requested ratio is snapped to
the nearest diagonal, so the grid resolves a ratio only to +/- w/2, and every output
names the diagonal actually used.

Replicates are averaged **within** a bin before the maximum is taken. Letting each
replicate pick its own best bin and averaging those gives a number belonging to no
single bin (for CasE, 81x versus 87x on one trajectory, 25.9x versus 20.8x on another).

**Two filters, applied asymmetrically.**
* `min_depth` drops a bin unless its **thinnest** member (both conditions, every
  replicate) holds that many events. Applied everywhere.
* `max_cv` drops a bin whose replicates disagree by more than that SD of **ln** fold
  change (0.15 ln = 0.22 log2). Applied only when **searching** for an optimum, so a
  noisy thin bin cannot win; not when reading a ratio chosen elsewhere, where the spread
  is a result rather than a disqualification.

**Optional detection limit.** `detection_limit: 3.0` raises every response to
3 x SD(untransfected response) / sqrt(events in the bin) before dividing, so a
denominator at background cannot inflate a ratio. Needs the untransfected sample.

**Edge of the window.** An optimum on the first or last diagonal that offered any bin is
flagged: the window did not contain the peak, so it is not an optimum.

## Calibration: when to apply it

A ratio read off the marker axes is an **intensity** ratio. The offset c, from a 1:1
two-colour control (ODR in logicle space, the same fit as the pipeline's
`process_two_color_controls`), is the log10 intensity ratio numerator:denominator at
which the markers are equimolar; **molar log10 ratio = raw log10 ratio - c**.

* **Within one experiment**, where the arms share a chemistry-matched control, apply it.
* **Between experiments**, do not. A control tube carries the same preparation
  variability as any other tube (0.26 decades measured between an experiment and its own
  control at identical chemistry and mix). Raw ratios also stay traceable on the heatmap.

Measure c for a run, with an independent median cross-check:

```bash
python two_colour_calibration.py RUN_DIR --numerator PB450-A --denominator APC-A750-A --control controls_tube5 --median-check
```

`--control` is the suffix of the control's sample id; `describe_run` lists the
two-colour controls declared on the run's Controls sheet. Check the sign against the
data if in doubt: c should be close to the median of log10(numerator/denominator) in the
1:1 tube.

## Three markers

A trajectory lives on a plane. On a three-marker run the third marker is held at one
level of its own (usually coarser) grid, never averaged over, because averaging would
mix doses you did not choose to vary. The engine refuses a three-marker run until you
say which level. In notebook 05 set `SLICE_CHANNEL`, `SLICE_BIN` and optionally
`SLICE_EDGE_COUNT`; in a config, the keys `slice_channel`, `slice_bin`,
`slice_edge_count`. `slice_levels()` lists the levels with their events. Run once per
level and read the trend: whether the optimum moves with the third marker's dose.

Every output names the level it was computed at, as `PB450-A slice 6 (10^5.00-10^5.50)`:
the notebook's printouts and profile title, the `slice` column of `ratio_profile_slice<N>.csv`,
`trajectory_table.csv` and `diagonal_profiles.csv`, and `run_settings.json`. The notebook
writes each level to its own `ratio_profile_slice<N>` and `panel_slice<N>` files, so running
several levels does not overwrite earlier ones. On the panel, the scatter shows only the cells
inside that level, and the bars carry the slice label.

If the ratios were **designed** (a titration where you chose y:x and z:x, as in the
NOR and NAND gates), use `../optional_cotransfection_ratio_scan/` instead.

## Files

| file | what it does |
|---|---|
| `bin_trajectories.py` | **the engine.** `describe_run`, `load_system`, `slice_levels`; a `System` gives `profile`, `optimum`, `peak`, `diagonal_for`. Used by notebook 05 and `trajectory_panel.py`. |
| `trajectory_panel.py` | **the panel.** Config-driven: every system's optimum, every system read at every optimum, bars plus an optional scatter illustration, and the tables. |
| `two_colour_calibration.py` | the offset c from a 1:1 control. Library and CLI. |
| `rebin_finished_run.py` | the binning the engine calls; also a CLI that re-runs the pipeline's per-bin statistics at any width. |
| `ratio_profile.py` | single-cell ratio x dose profile with WLS dose adjustment, a fitted optimum, t intervals and Welch/Holm comparisons. Writes `summary.json`. |
| `ratio_slice_from_fit.py` | named ratio slices on single cells, with escaper fraction and bimodality per slice. |
| `trajectory_sampling.py` | the previous engine, kept for its `heatmap_inputs` reader. Not used by the notebook or the panel; see "Legacy" below. |
| `config_template.json` | a filled-in config skeleton. |

## Running it

Look at a run first; this loads no events:

```bash
python -c "import sys; sys.path.insert(0, 'trajectory_sampling'); from bin_trajectories import describe_run; describe_run('RUN_DIR')"
```

Build a panel from a config (copy `config_template.json`, fill in roots and groups):

```bash
python trajectory_panel.py --config my_config.json --output my_panel
```

Outputs in `my_panel/`: `trajectory_bars`, `trajectory_scatter` and `trajectory_panel`
(PDF and PNG), `trajectory_table.csv` (every bar: value, replicates, depth, winning bin,
diagonal used), `diagonal_profiles.csv` (every system's full profile) and
`run_settings.json` (grid, filters, offsets, directions, replicates). Use one output
folder per analysis; the file names are fixed.

## `trajectory_panel.py` config

Roots may be absolute, `~`-relative, or relative to the config file (the portable
choice if the config goes into version control).

| key | default | meaning |
|---|---|---|
| `numerator`, `denominator` | required | input channels; the ratio is numerator : denominator |
| `edge_count` | run's own | bin edges over the run's window; 17 = 0.25 decade over 10^3-10^7, 9 = 0.5. Systems must end up on one width |
| `min_depth` | 100 | events in the thinnest member of a bin |
| `max_cv` | 0.15 | SD of ln FC across replicates; optimum search only |
| `detection_limit` | null | e.g. 3.0; needs `untransfected` |
| `untransfected` | `controls_ntf` | suffix of the untransfected sample id |
| `direction` | null | null reads each pair's `effect_direction`; `suppression` / `activation` overrides it |
| `calibrate` | false | molar ratios from each system's `control` |
| `slice_channel`, `slice_bin`, `slice_edge_count` | null | three-marker runs only |
| `systems[]` | required | one per bar colour: `name`, `root`, `contrast_group`, and optionally `max_decade`, `colour`, `defines_ratio` (default true), `pinned_ratio` (`"3:1"`, or a log10 number, in the reported units), `control`, `calibration_root` |
| `panel` | | `scatter` (true), `scatter_system`, `scatter_sample` (default: first EXP sample), `scatter_x` (`numerator` / `denominator`), `scatter_points`, `axis_floor`, `axis_top`, `tick_decades`, `numerator_label`, `denominator_label`, `scatter_xlabel`, `scatter_ylabel`, `bar_tick_prefix`, `bar_xlabel`, `bar_ylabel`, `yscale` (`linear` / `log`), `ratio_colours`, `bar_span`, `group_pitch`, `max_bar_width`, `show_slice` (true), `figsize`, `bars_figsize`, `scatter_figsize`, `legend_columns`, `dpi` |

`defines_ratio: false` marks a flat system: a surface with no response has no optimum,
so it is read at the ratios the working systems set, which is where its flatness is
the point. `pinned_ratio` fixes a system's trajectory by hand, the honest choice when
its optimum moves with an analysis choice. `calibration_root` lets a system borrow
another run's control.

Colour carries one thing per panel: the **ratio group** on the scatter and the bar
tick labels, the **system** on the bars.

## Validation

Run against the manuscript data on 2026-12-11 with two configs (kept outside the
release because they hold this machine's paths):

| figure | config | result |
|---|---|---|
| Figure 2 D/E | five CasE systems, 0.25 decade, depth 100, raw ratios | all ten bars, replicates, depths and medians identical to the published table (92.1 / 22.3 / 22.1 / 1.2 / 1.0 at 1:3.2; 20.2 / 55.3 / 47.5 / 1.1 / 1.2 at 5.6:1) |
| Figure 4 D | 11/30 miR-122, 0.25 decade, window 10^6.25, depth 100, detection limit 3, calibrated | 15.77 / 9.52 / 9.78 / 14.08 and every replicate identical to the published panel; ratio labels 26:1 and 4.6:1 from the measured offset c = -0.16 |

## Which ratio tool to use

| your situation | use |
|---|---|
| You **designed** the ratios (a titration, three markers, as in the NOR and NAND gates). | `../optional_cotransfection_ratio_scan/` |
| Ratios are **stochastic** (a poly-transfection) and you want a few named slices with the shape of the output distribution in each: escaper fraction, bimodality. | `ratio_slice_from_fit.py` |
| Ratios are **stochastic** and you want the best ratio found for you, read off the same bin grid the heatmaps render. | notebook 05 / `trajectory_panel.py` |

`ratio_slice_from_fit` wants a fitted slope rather than an offset;
`equimolar_offset(run, numerator, denominator)` returns `(offset, slope)`, and that
slope is its `fitted_slope` when `binning_channels = (numerator, denominator)`.

## Known limitation

A trajectory value is a maximum over bins, so it grows with the number of bins sampled.
Halving the bin width in one dataset raised an observed peak from 7.97x to 9.46x; at
constant cells per bin it plateaued near 0.25 decades. Values are comparable only
between runs binned the same way. Always report the grid and the depth floor with the
number; `run_settings.json` records both.

## Legacy: `trajectory_sampling.py`

The previous engine. It also reads the `heatmap_inputs` export, but that reader has
known problems: it assumes 0.5-decade bins, pools every non-reference condition in the
export, takes x and y from tuple positions rather than channel names, and its `pooled`
estimator applies no depth filter. Its `rebin` path uses a fixed direction rather than
`comparisons.csv`. Use `bin_trajectories.py` instead; it reads the same events at the
same grid as the heatmaps without needing the export.
