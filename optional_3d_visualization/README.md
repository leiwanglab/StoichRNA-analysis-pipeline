# Optional individual-event 3D scatter workflow

Use `../cytoflow_beginner_3d_scatter_visualization.ipynb` or the pipeline CLI to
plot a spreadsheet-defined list of individual biological replicates. Each
point uses the measured compensated fluorescence values of one cleaned event.
The notebook imports `cytoflow_pipeline.notebook_api`; the portable Jupyter API
0.5.0 exposes the same implementation through its adjacent facade.

```python
from cytoflow_pipeline.notebook_api import run_3d_scatter_workflow
result = run_3d_scatter_workflow("sample_list.xlsx", output_path="new-empty-folder")
```

```bash
cytoflow-pipeline scatter3d sample_list.xlsx --output new-empty-folder
```

## Supplied example

`sample_list.xlsx` selects NAND-A1, NAND-B1, NAND-C1, and NAND-D1, biological
replicate 1 of the current NAND experiment. The retained Parquet files contain
all 231,447, 218,890, 254,450, and 239,389 cleaned events, respectively. Stable
event IDs and original compensated values are preserved. Source hashes,
replicate assignments, and scale provenance are recorded in
`data/provenance.json`.

The example displays a deterministic subset of 15,000 original events per
sample. Set `max_points_per_sample=0` to display all finite events. Shared
color limits always use the entire finite source list before downsampling.
Every displayed event and its original ID are saved for inspection.

## Spreadsheet contract

The workbook has `Samples`, `Settings`, and `Guide` sheets. One included sample
is valid. Relative paths start at the workbook folder unless `project_root`
is supplied to the API or CLI.

| Samples column | Meaning |
|---|---|
| `include` | `yes` to include, `no` to skip. |
| `sample_name` | Unique display and output-folder name. |
| `file_path` | Cleaned event Parquet, CSV, TSV, or XLSX file. |
| `sheet_name` | XLSX sheet name/index; ignored for other formats. |
| `filter_column`, `filter_value` | Optional selection from a shared event table. |
| `sample_id`, `condition`, `biological_replicate` | Optional identity declarations checked against source metadata when present. |

Use one biological replicate per row. Mixed replicate tables need a selector.
Required numeric columns are the configured x/y/z/color variables. The workflow
retains source event identities, or creates row-based identities when a legacy
table has none. Non-finite coordinate/color rows are excluded and counted.

## Current batch heatmap formatting

The supplied Settings are generated from the current optional batch heatmap
workbook: `jet`, logarithmic fluorescence colors, PB450-A/APC-A750-A/ECD-A
axis order, FITC-A color, a.u. labels, bold scientific-notation ticks,
DejaVu Sans, base font size 12, PNG DPI 200, and shared axis upper limits of
10⁷. Saved logicle domains supply negative lower bounds for spatial axes.

Each sample uses the same saved transforms, palette, exact color min/max,
labels, font, marker styling, and camera. Static PNG/PDF and interactive HTML
use the same color mapping. Color limits may be fixed in `color_min` and
`color_max`, or left blank for one pooled range across the full list.

For log colors, zero and negative FITC-A values appear in a separate dark-navy
trace with a legend key. Their original values remain in hover information and
event tables. Linear and logicle color modes also remain configurable.
The colorbar represents individual FITC-A intensity. Fold-change heatmaps
represent ratios, so their numeric limits and units have a different meaning.

HTML controls switch axes and colors independently. Adaptive axes fit each
displayed event cloud. Adaptive color limits use one shared full-list range.
Use Fixed axes for direct comparison. The batch gallery contains all samples
in one self-contained HTML document.

## Outputs and reproduction

Each sample folder contains PNG, PDF, HTML, a settings JSON record, and its
exact plotted-event Parquet table. The root contains `3d_scatter_summary.csv`,
`3d_scatter_batch_manifest.json`, and `3d_scatter_gallery.html`. The manifest
records settings, source/output hashes, replicate identity, sampling seeds,
shared limits, scales, palette, labels, and camera.

Rebuild retained examples with `python -m tools.prepare_3d_scatter_examples
--source-run /path/to/standardized/output`; rebuild the workbook with the
bundled Node runtime running `tools/build_3d_scatter_sample_list.mjs`.

These are descriptive figures. Biological-replicate inference remains in the
standardized analysis outputs. See [USER_PROTOCOL.md](USER_PROTOCOL.md).
