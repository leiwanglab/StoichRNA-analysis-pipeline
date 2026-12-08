# Optional processed-data heatmaps

Use `../cytoflow_processed_heatmap_visualization.ipynb` after processing data.
This separate reporting workflow accepts one or more samples from
`sample_list.xlsx`. It reads Parquet, CSV, TSV, or XLSX response summaries and
exports comparable fluorescence and/or fold-change heatmaps as PNG, PDF, and
interactive HTML. Notebook API 0.5.0 and the pipeline CLI use the same
`cytoflow_pipeline.heatmaps.run_heatmap_workflow` implementation.

See [USER_PROTOCOL.md](USER_PROTOCOL.md) for the operating procedure.

## Generate inputs from the main workflow

The main notebook and lab pipeline save measured expression summaries at
`summaries/inference/sample_response_summaries.parquet` even when replicate
inference is disabled. Paired analyses also save expression-level ratios in
`summaries/inference/replicate_observations.parquet`. These are distinct from
the prediction and ratio-coordinate datasets under `cotransfection/`.

Use the shared API to create a portable input dataset and editable workbook:

```python
from cytoflow_pipeline.notebook_api import prepare_heatmap_inputs, run_heatmap_workflow
# In the portable release, import from cytoflow_analysis_functions instead.
inputs = prepare_heatmap_inputs(
    main_result.output_path,
    output_path="new_heatmap_inputs",  # outside the source analysis
    mode="both",
    # reference_condition="NAND-D",  # inferred when saved comparisons are unambiguous
    # conditions=["NAND-A"],         # optional subset; one sample is valid
)
figures = run_heatmap_workflow(inputs.sample_list, output_path="new_heatmap_figures")
```

```bash
cytoflow-pipeline heatmap-inputs /path/to/main_analysis --output new_heatmap_inputs --mode both
cytoflow-pipeline heatmaps new_heatmap_inputs/sample_list.xlsx --output new_heatmap_figures
```

The exporter reads saved transforms and binning parameters, inverts response
bin means into linear intensity, and copies eligible saved paired ratios.
It preserves the source event threshold and creates the complete configured
bin grid. For NAND, it uses PB450/APC/ECD display order and the NAND-D reference
baseline. Other panels use saved channel order; `display_channels` can override
it. Multiple references or directions must be separated explicitly rather
than pooled. Technical-replicate duplicates are rejected.

The output contains `sample_list.xlsx`, `data/processed_responses.csv`, saved
axis transforms, and `heatmap_input_manifest.json` with source/output hashes.
Relative paths make the input folder portable. Source runs remain unchanged.
Use `mode="fluorescence"` if paired inference was not enabled; saved fold changes
are required for either fold-change mode. Two or three inputs are supported;
one-input experiments use the main workflow's one-dimensional figures.

## Spreadsheet contract

`Samples` has one included row per displayed sample or condition:

| Column | Meaning |
|---|---|
| `include` | yes/no; blank means yes |
| `sample_name` | Unique figure label and filename |
| `file_path` | Processed table; relative to the workbook folder by default |
| `sheet_name` | XLSX sheet name or zero-based index; blank defaults to 0 |
| `filter_column`, `filter_value` | Optional exact selector for a combined table |
| `scale_file`, `scale_channel` | Required with logicle-valued fluorescence summaries; saved pipeline logicle-parameter JSON and channel name |

`Settings` has `setting`, `value`, and an optional description. All settings
apply to the whole list. Unknown settings and duplicate setting names fail
validation. `dimension_order` and `expected_replicates` use JSON arrays.
Blank min/max settings select the pooled range once per heatmap type. Fixed
limits are supplied in original intensity/ratio units, including when colors
use a logarithmic scale. Both endpoints must form a finite increasing range.

`Bin labels` defines shared x/y/panel bin IDs and labels. Its columns are
`dimension` (`x`, `y`, `panel`), `bin` (integer), and `label`. Every observed ID
must be covered when labels are supplied. Extra IDs preserve absent bins and
panels. Without labels, the common grid spans the observed integer ranges.
Exact intervals remain available in interactive hover text. Numeric axis labels
are independent of bin positions. `x_axis_scale` and `y_axis_scale` support
`bin` (categorical), `linear`, `log`, or `logicle`. For numeric axes, supply
`x_bin_edges` and `y_bin_edges` as JSON arrays of raw boundaries in display-bin
order (one more edge than bins). Logicle axes also require `axis_scale_file`
and `x_scale_channel` / `y_scale_channel`, pointing to saved channel transforms.
The workflow reuses these transforms to draw the true cell boundaries, decade
major labels, and unlabeled minor ticks. It never refits or infers boundaries
from interval text. The example uses the saved negative lower bound followed
by the configured positive expression edges.

## Processed-table contract

The table contains a saved 2D/3D integer bin tuple, a response column, optional
biological replicate ID, and optional event count. Select their actual column
names in Settings. Tuple strings, NumPy arrays from Parquet, and tuples from
XLSX are accepted. One row per biological replicate/bin is required. Collapse
technical replicates upstream. Duplicate rows are rejected rather than pooled.

For canonical `summaries/inference/sample_response_summaries.parquet`, use
`filter_column=condition`, the appropriate condition value, the original
`bin_3d`, `value_column=FITC-A_comp_logicle_mean`,
`count_column=FITC-A_comp_logicle_count`, `input_value_scale=logicle`, and each
row's `scale_file` pointing to that run's `gating/logicle_parameters.json` with
`scale_channel=FITC-A`. For that pipeline's input tuple order ECD/PB450/APC,
set `dimension_order=[1,2,0]` to put PB450 on x, APC on y, and ECD in panels.
Bin labels refer to the resulting display order. The saved transform is
inverted before averaging; it is never refitted.

For canonical replicate fold-change observations, select
`fold_change_column=directional_fold_change`,
`count_column=n_experiment_events`, `eligibility_column=eligible_for_inference`,
and the desired contrast via `filter_column=contrast_group`.
The saved eligibility flag preserves the original two-sided event eligibility
without deriving it from just one member. Set
`mode=fold_change`; a response column and reference row are then unnecessary.

For a precomputed mean table, leave `replicate_column` blank. Each bin must
appear once, and upstream completeness is the user's responsibility. A
single-row sample list works for fluorescence or a precomputed fold-change
table. Deriving paired fold change from intensity requires the reference to
be included (a self-reference is valid).

## Shared scientific and visual rules

- Fluorescence is the unweighted arithmetic mean in linear response space.
- Fold change is the geometric mean of paired biological-replicate ratios,
  equivalent to exponentiating the mean log2 ratio used in Stage 4.
- Every expected replicate must contribute an eligible value. Missing members,
  low event counts, and nonfinite responses produce `NA`. Nonpositive paired
  responses cannot define a ratio. No missing value is imputed as zero.
- Explicit `expected_replicates` catches a missing entire replicate. When
  omitted, the required IDs are those observed in that sample.
- All samples share grid, ticks, axis labels, panel order, figure dimensions,
  font, annotation format, colormap, normalization, min/max, and missing color.
- Figures use square panels, larger bold labels on every subplot, and compact
  scientific notation. Missing cells appear dark navy (`#00133d`) with one legend key;
  `label_missing=yes` adds individual `NA` labels. Missing values remain `NA`
  in exported tables regardless of the display setting.
- ECD-A panel titles show individual bin upper bounds, supplied in
  `panel_bin_upper_limits` (JSON array, raw units). Full intervals remain in hover text.
- `x_upper_limit`, `y_upper_limit`, and `z_upper_limit` crop the view; allowed
  values are 1e3, 1e4, 1e5, 1e6, and 1e7. The NAND examples default to 1e7.
  X/Y use numeric raw fluorescence limits; Z includes ECD-A bins whose upper
  boundaries are at or below the selection. All 729 positions remain in the
  value/completeness exports, and pooled color limits are unaffected.
- Each batch includes an `index.html` gallery with synchronized dropdowns for
  all samples and opens in interactive view. Subplot sizes stay fixed across
  limit changes; the whole canvas scales with its container, including text and ticks.
  Standalone HTML has the same controls. The notebook offers optional
  `ipywidgets` dropdowns and a Generate button for new static/HTML exports; without
  widgets, use the central `UPPER_LIMITS` values or HTML controls. The pipeline CLI
  accepts `--x-upper-limit`, `--y-upper-limit`, and `--z-upper-limit` overrides.
- HTML uses the same sampled Matplotlib palette; log colors transform values
  consistently while colorbars and hover report original units.
- Fixed-range saturation counts are recorded in the summary. Record fixed
  limits for comparisons across batches, since pooled ranges depend on the list.

Shared display settings cannot establish scientific comparability between
incompatible bin definitions, response units, channels, or acquisition/calibration
conditions. Supply compatible processed datasets and their saved bin labels.
These descriptive plots do not generate significance tests or authorize a run.

## Retained NAND example

`data/nand_processed_responses.csv` contains 5,078 measured expression-level
replicate/bin rows from the current Exp_20260327_1 notebook analysis. Source
copies of `summaries/inference/sample_response_summaries.parquet`,
`summaries/inference/replicate_observations.parquet`, the saved logicle
parameters, analysis plan, and binning record are retained in
`data/expression_sources/`. The source hashes and exact mappings are in
`data/provenance.json` and the workbook's Guide sheet. No raw events are loaded.

The four sample-list rows select NAND-A/B/C/D, each with biological replicates
1–3. X is PB450-A expression, Y is APC-A750-A expression, and the nine panels
are ECD-A expression intervals. The labels describe measured fluorescence
intervals in instrument units, using the saved binning edges. The full 9×9×9
grid includes completely absent high-expression bins. FITC-A intensity means
use the inverse of saved logicle bin means. The `fold_change` column copies
the saved expression-level NAND-D / condition paired ratios, with original
eligibility preserved; NAND-D/D supplies the baseline 1 where complete.

Examples generated from this workbook are retained at
`examples/nand_processed_heatmaps/` in the repository.

## Outputs and API

```python
from cytoflow_pipeline.notebook_api import run_heatmap_workflow

result = run_heatmap_workflow(
    "sample_list.xlsx",
    output_path="new_heatmap_output",
    mode="both",  # optional override; otherwise use Settings
)
```

```bash
cytoflow-pipeline heatmaps sample_list.xlsx --output new_heatmap_output --mode both
```

The output folder must be empty. Canonical completed run directories are
protected. Sources remain unchanged. The workflow writes per-sample figures,
`heatmap_values.csv`, `heatmap_summary.csv`, and `heatmap_batch_manifest.json`
with input hashes, output hashes, settings, common grid, resolved limits, and
numeric axis geometry/ticks plus the saved axis-transform source hash.
