# Optional co-transfection ratio scan

Score a **designed** co-transfection ratio series — the analysis behind the NOR and
NAND gate work — on a finished Notebook 02 run.

Three markers. One is the reference axis; the other two each carry a ratio
multiplier you chose at transfection. Every (y, z) pair in the design grid is one
*design*; the cells belonging to it are those lying near that design's line in three
dimensions, and each design is scored against its paired control.

Use this when the ratios are ones you **dialled in**. When the ratios are stochastic,
as in a poly-transfection where the spread within one tube is the experiment, use
`../trajectory_sampling/` instead — its README has the comparison table.

The analysis itself is `cytoflow_cotransfection.run_cotransfection_analysis`, which
already ships inside `cytoflow_analysis_functions.py`. Nothing here reimplements it.
What this module adds is the adapter that lets it run **after** the main workflow
rather than only inside the four-colour notebook.

## Why an adapter is needed

`run_cotransfection_analysis` was written as a stage inside the four-colour core
workflow, so it expects objects that only exist in that notebook's memory. This
module rebuilds them from what a finished run already saved:

| it expects | reconstructed from |
|---|---|
| `logicle_scales` | `notebook_analysis/gating/logicle_parameters.json` |
| `raw_ticks_by_channel`, `raw_tick_positions_by_channel` | the same parameters, through `make_adaptive_logicle_raw_ticks` |
| `clean_data_path` | `notebook_analysis/clean_data/` |
| `control_metadata` | `metadata/controls.csv` + `metadata/samples.csv` |
| sample metadata CSV | `metadata/comparisons.csv` |
| `reference_bin_edges_linear` | `metadata/experiment.yaml` |

Nothing is refitted. The logicle transforms are read back from the parameters the
main analysis fitted, so slices land on the same scale as the gating and the
heatmaps. Two column-name translations are worth knowing: 0.5.0 calls `type`
`control_type` and `channel_x` / `channel_y` `source_channel` / `paired_channel`;
and the clean-data workbooks are named after the **FCS file**, so a control whose
sample id is `exp_..__controls_tube6` is stored as `Tube6_clean_data.xlsx`.

## What you must supply

The ratio design table — the part that is not in the data. One row per designed
ratio, with a label and a positive multiplier:

| parts | fold_change |
|---|---|
| 0.1x | 0.10 |
| 0.33x | 0.33 |
| 1x | 1.00 |
| 3x | 3.00 |

`ratio_scan_template.xlsx` is a working copy. `parts` is the human-readable label and
`fold_change` is the multiplier applied to that axis. The y and z axes may share one
file, which is the usual case, or have different ones.

Your experiment also needs **two-colour controls** — a tube with both markers
co-delivered 1:1 for each axis pair — declared in the Controls sheet. Without them
no ratio reference can be fitted and the scan stops with that message.

## Running it

```bash
python cotransfection_from_run.py RUN_DIR --x APC-A750-A --y FITC-A --z PB450-A --response ECD-A --ratios ratio_scan_template.xlsx --output scan_out
```

`--x` is the reference axis. `--tube-radius` sets the half-width of the slice around
each design's line (0.05 by default), `--min-bin-count` the event floor per bin, and
`--plot-all-designs` saves a scatter for every grid point, which is slow but is the
best way to see whether your slices actually contain cells.

From Python, or the notebook:

```python
from cotransfection_from_run import run_from_finished_run

result = run_from_finished_run(
    RUN_DIR,
    axis_channels={'x': 'APC-A750-A', 'y': 'FITC-A', 'z': 'PB450-A'},
    ratio_files={'y': 'ratio_scan_template.xlsx', 'z': 'ratio_scan_template.xlsx'},
    response_channel='ECD-A',
    output='scan_out',
)
```

`notebooks/06_cytoflow_cotransfection_ratio_scan.ipynb` walks the same path.

## Outputs

| file | holds |
|---|---|
| `cotransfection_foldchange.xlsx` | per design, per bin, per pair: fold change, t statistic, FDR-adjusted p, event counts |
| `cotransfection_slice_statistics.xlsx` | one sheet per sample: the binned response inside each design's slice |
| `cotransfection_retention_summary.xlsx` | how many cells each design actually captured |
| `ratio_designs.xlsx` | the expanded design grid |
| `two_color_fits/`, `slicing_qc/`, `retention_heatmaps/`, `foldchange_heatmaps/` | figures |

Read the retention summary before the fold changes. A design whose slice caught few
cells will still produce a fold change, and it will not mean much.

## A known upstream problem

`_plot_retention_heatmap` inside `cytoflow_cotransfection` calls `tight_layout()` on a
figure that already has a colorbar. Matplotlib allowed this once; since 3.6 it raises,
and `environment.yml` does not pin matplotlib — so on a fresh install the scan dies on
a QC figure after doing all the real work.

That function is inside the release's checksum-verified embedded source and cannot be
fixed from here, so `cotransfection_from_run.py` neutralises that one call for the
duration of the run (`tolerate_tight_layout`). The only consequence is slightly looser
spacing on the retention-heatmap figure; every other `RuntimeError` still propagates.
Remove the workaround once the stage is fixed upstream or matplotlib is pinned.
