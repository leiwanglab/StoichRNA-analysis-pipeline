# Optional co-transfection ratio scan

Score a **designed** co-transfection ratio series (the analysis behind the NOR and
NAND gate work) on a finished Notebook 02 run.

Three markers. One is the reference axis (x); the other two (y, z) each carry a ratio
multiplier you chose at transfection. Every (y, z) pair in the design grid is one
*design*; the cells belonging to it are those lying near that design's line in three
dimensions, binned along the reference axis, and each design is scored against its
paired control.

Use this when the ratios are ones you **dialled in**. When the ratios are stochastic,
as in a poly-transfection where the spread within one tube is the experiment, use
`../trajectory_sampling/` instead; its README has the comparison table.

**Start with `notebooks/06_cytoflow_cotransfection_ratio_scan.ipynb`.**

## What it does

Exactly what Notebook 02's co-transfection stage does when `cotransfection.enabled` is
true, run afterwards on the saved run:

1. **Slice.** `cytoflow_cotransfection.run_cotransfection_analysis` fits each design
   line from the two-colour controls, keeps the cells within `tube_radius` of it in
   every sample, and bins them along the reference axis. Its event-level fold-change
   step is turned off.
2. **Infer across biological replicates.**
   `cytoflow_pipeline.slicing.compute_cotransfection_replicate_inference`: for every
   contrast group, design and bin, one paired log2 contrast per biological replicate
   pair, a t test across replicates, Benjamini-Hochberg within the contrast group, and
   bootstrap intervals. Cell events are never treated as replicates.

Everything that describes the run is read with the pipeline's own loaders
(`load_experiment_config`, `load_metadata`): the reference-axis bin grid and event
floor, statistics settings and seeds, the resolved comparisons (unresolved rows are
skipped), the controls (control types matched in any case), and the fitted logicle of
every channel. Nothing is refitted.

Comparisons are scored **one by one**, so a truth table with one EXP against several
controls (NOR: D vs A, B and C) gives one result per comparison.

## What you supply

* **The axes**: `x` (reference), `y`, `z`, three different input channels of the run.
* **The ratio design table**, one row per designed ratio; `parts` is the label you will
  see, `fold_change` the multiplier applied to that axis. y and z may share one file:

  | parts | fold_change |
  |---|---|
  | 0.1x | 0.10 |
  | 0.33x | 0.33 |
  | 1x | 1.00 |
  | 3x | 3.00 |

  `ratio_scan_template.xlsx` is a working copy.
* Optionally **base multipliers** (default 1:1:1: design "1x / 1x" is equal amounts of
  all three markers), `tube_radius` (0.05) and `curve_points` (1000).

If the run's own `cotransfection` block is **enabled** in its metadata, its values are
the defaults and anything you pass overrides them. If it is disabled, its contents are
form defaults nobody chose, so they are ignored.

The run must declare **two-colour controls** linking x with y and x with z (either
order) on its Controls sheet. This is checked before any slicing.

## Running it

```bash
python cotransfection_from_run.py RUN_DIR --x ECD-A --y PB450-A --z APC-A750-A --ratios RUN_DIR/ratio_scan.xlsx --output scan_out
```

Optional: `--ratios-z` (a different table for z), `--base-multipliers X Y Z`,
`--tube-radius`, `--curve-points`, `--edge-count` (reference-axis grid; default the
run's own), `--plot-all-designs` (a scatter for every design: slow, but the best way to
see whether slices contain cells), `--replace-output`. The output folder must be new or
empty unless `--replace-output` is given, so figures from an earlier design cannot mix
in.

From Python:

```python
from cotransfection_from_run import run_from_finished_run

result = run_from_finished_run(
    RUN_DIR, output='scan_out',
    axis_channels={'x': 'ECD-A', 'y': 'PB450-A', 'z': 'APC-A750-A'},
    ratio_files={'y': 'ratio_scan.xlsx', 'z': 'ratio_scan.xlsx'},
)
result['inference'].inferential_results     # one row per contrast group, design, bin
```

## Outputs

| file | holds |
|---|---|
| `cotransfection_replicate_inference.xlsx` / `.html` | **the results**: per contrast group, design and reference bin, the geometric-mean fold change across replicate pairs, CI, replicate-level p and BH-adjusted p; also the per-replicate observations and the omitted bins with reasons |
| `cotransfection_retention_summary.xlsx` | how many cells each design captured in each sample: read this first |
| `cotransfection_slice_statistics.xlsx` | one sheet per sample: the binned response inside each design's slice |
| `ratio_designs.xlsx` | the expanded design grid |
| `scan_settings.json` | axes, design files, multipliers, radius, grid, statistics settings |
| `two_color_fits/`, `slicing_qc/`, `retention_heatmaps/`, `foldchange_by_biological_replicate/` | figures |

A design whose slice caught few cells still produces a number; check retention first.

Notebook 06 also writes `worst_case_margins.csv` for truth tables: per design and bin,
the minimum fold change across the contrast groups and which one limits it.

## Validation

Run on the 0.5.0 NOR gate run (`Exp_20260325_2`; x = ECD-A, y = PB450-A,
z = APC-A750-A, 0.1-10x design, 1:1:1) on 2026-12-11: all three comparisons scored
separately (161-166 tested bins each, 3 replicate pairs); two-colour slopes 1.397 /
1.369 / 1.029; best worst-case design Csy4 10x / CasE 10x at 40.7x (bin 6) and 26.0x
(bin 5), limited by D vs C, matching the earlier analysis of the same data
(39.9x / 26.6x).

## Two things the code works around

* **Retention heatmaps and `tight_layout`.** Importing cytoflow switches matplotlib to
  constrained layout for the whole session, and `_plot_retention_heatmap` then calls
  `tight_layout()` on a figure with a colorbar, which matplotlib refuses. The same error
  would stop the main workflow with co-transfection enabled. `tolerate_tight_layout`
  turns that one refusal into a warning while the scan runs (the figure keeps its
  constrained layout); every other error propagates.
* **File names containing a dot** (e.g. `0.33x.fcs`). The stage takes `Path(name).stem`
  of each sample name, which would cut `0.33x` to `0`; the adapter passes names with a
  dummy suffix so the right clean-data workbook is read.

Two samples whose FCS files share a name (in different folders) would share one
clean-data workbook in Notebook 02; the adapter refuses that case rather than silently
using the survivor for both.
