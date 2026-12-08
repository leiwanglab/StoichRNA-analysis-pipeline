# Cytoflow Jupyter Notebook API 0.5.0 workflow protocol

**Release:** `cytoflow-jupyter-api-0.5.0`  
**Platform:** Experiment-level Jupyter analysis  
**Formal project installation required:** No  
**Formal lab ingestion required:** No  
**Output authority:** Exploratory experiment artifact

## 1. Purpose and scope

This release provides one self-contained notebook API and four ordered
workbooks:

1. pre-gating QC, interactive morphology gates, and metadata-form generation;
2. channel-driven two-, three-, or four-color analysis with
   biological-replicate inference; and
3. optional static and interactive 3D scatter plots; and
4. optional processed-data fluorescence/fold-change heatmaps from a sample list.

The adjacent `cytoflow_analysis_functions.py` contains a checksum-verified
snapshot of the internal analysis source. Users import this one file directly;
they do not install the `cytoflow-pipeline` project. Normal third-party Python
packages, including Cytoflow, remain required and are declared in
`environment.yml`.

The notebook platform is exploratory. It does not establish raw-data custody,
an approved gate package, immutable run provenance, or a formal lab record.

## 2. Release contents

```text
cytoflow-jupyter-api-0.5.0/
  README.md
  JUPYTER_NOTEBOOK_WORKFLOW_PROTOCOL.md
  SHA256SUMS
  environment.yml
  requirements.txt
  cytoflow_analysis_functions.py
  cytoflow_unified_experiment_analysis.py
  notebooks/
    01_cytoflow_define_morphology_gates.ipynb
    02_cytoflow_unified_experiment_analysis.ipynb
    03_cytoflow_optional_3d_scatter.ipynb
    04_cytoflow_processed_heatmaps.ipynb
  optional_heatmap_visualization/
    sample_list.xlsx
    USER_PROTOCOL.md
    README.md
    data/
      nand_processed_responses.csv
      provenance.json
  optional_3d_visualization/
    sample_list.xlsx
```

Do not separate the notebooks from `cytoflow_analysis_functions.py`. The API
file may be copied with the notebooks as a unit, but third-party dependencies
must still exist in the active Python environment.

### 2.1 Public API surface

Normal users need only these orchestration functions:

| Workflow | Public functions |
|---|---|
| Inventory and QC | `prepare_notebook_preprocessing` |
| Interactive gates | `load_fcs_for_interactive_gating`, `collect_gate_vertices`, `load_gate_coordinates`, `make_polygon_gate` |
| Data-input form | `generate_notebook_metadata_form`, `finalize_notebook_metadata_form` |
| Analysis | `prepare_notebook_analysis`, `run_notebook_analysis` |
| Optional 3D plots | `Scatter3DSettings`, `run_3d_scatter_workflow`, `plot_3d_scatter`, `plot_3d_scatter_plotly` |
| Optional processed heatmaps | `HeatmapSettings`, `run_heatmap_workflow` |
| Release verification | `notebook_release_info` |

The same file also exposes the tested advanced helpers used by the notebooks:

- morphology and preprocessing: `apply_morphological_gating`,
  `estimate_autofluorescence`, `subtract_autofluorescence`,
  `bleedthrough_estimation`, `apply_bleedthrough_compensation`, and
  `get_logicle_scales`;
- binning and slicing: `apply_nd_binning`, `create_line_curve_points_nd`,
  `curve_based_subsampling_nd`, and `run_cotransfection_analysis`;
- statistics and reporting: `compute_replicate_aware_inference`,
  `save_replicate_heatmaps`, `save_replicate_intensity_heatmaps`,
  `write_replicate_inference_html`, and
  `write_replicate_inference_workbook`;
- descriptive compatibility functions: `compute_fold_change_from_csv`,
  `compute_fold_change_from_csv_1d`, `plot_binned_1d_fold_change`,
  `plot_binned_1d_stats`, and `plot_2d_heatmaps_by_3rd_bin_sns`.

The compatibility fold-change functions are descriptive only. Their historical
event-count statistics are not biological-replicate inference.

## 3. One-time environment setup

Extract the release, open Terminal in the extracted release folder, and run:

```bash
conda env create -f environment.yml
conda activate cytoflow-notebook-050
python -c "from cytoflow_analysis_functions import notebook_release_info; print(notebook_release_info())"
```

The final command must report version `0.5.0`, a source SHA-256 value, and
`formal_project_install_required: False`.

If a suitable `cf` environment already exists, activate it and run only the
verification command. Do not also install an older `cytoflow-pipeline` wheel in
the same notebook kernel.

Start Jupyter from the release root:

```bash
jupyter lab
```

Starting from the release root ensures the notebooks can find the adjacent API
file and the optional sample-list template.

## 4. Prepare the experiment folder

Create one folder for the experiment:

```text
DATA_ROOT/
  Samples/
    sample_01.fcs
    sample_02.fcs
    controls.fcs
  uORFs.xlsx                 # optional ratio library
```

Rules:

- Keep the original FCS files unchanged.
- Put all samples and controls somewhere under `DATA_ROOT/Samples/`.
- Nested folders are allowed.
- Filenames must be unique enough to support review.
- Keep ratio-library files at paths you can describe relative to `DATA_ROOT`.
- Do not put notebook outputs inside `Samples/`.

## 5. Workbook 1: preprocessing and morphology gates

Open `notebooks/01_cytoflow_define_morphology_gates.ipynb` and edit its **User
settings** cell.

### 5.1 Preprocessing settings

| Setting | Required entry | Allowed values and guidance |
|---|---|---|
| `DATA_ROOT` | Absolute experiment-folder path | Folder containing `Samples/`. |
| `EXPERIMENT_ID` | Stable experiment identifier | Usually `DATA_ROOT.name`; use letters, numbers, `_`, `-`, or `.`. Do not change after generating the form. |
| `DISPLAY_NAME` | Human-readable title | May equal the experiment ID. |
| `COLOR_DIMENSION` | Fluorescence-channel count | Exactly `2`, `3`, or `4`; includes the response channel. |
| `FLUORESCENCE_CHANNELS` | Analytical fluorescence channels | Explicit list such as `['PB450-A', 'APC-A750-A', 'ECD-A', 'FITC-A']`. Use `None` only when the displayed candidate list has exactly `COLOR_DIMENSION` entries. |
| `RESPONSE_CHANNEL` | Output/reporter channel | Exactly one entry from `FLUORESCENCE_CHANNELS`, such as `FITC-A`. |
| `GATING_REFERENCE_FILE` | Representative FCS path | Path relative to `DATA_ROOT/Samples/`, such as `NAND-A1.fcs`. Use a cellular sample, not beads. |
| `P1_X_CHANNEL` | P1 x-axis | Normally `FSC-A`. |
| `P1_Y_CHANNEL` | P1 y-axis | Normally `SSC-A`. |
| `P2_X_CHANNEL` | P2 x-axis | Normally `FSC-Width`. |
| `P2_Y_CHANNEL` | P2 y-axis | Normally `FSC-H`. |
| `REUSE_EXISTING_GATES` | Reuse saved vertices | `False` to draw gates; `True` only after reviewing the existing gate files and overlays. |
| `REPLACE_EXISTING_DATA_INPUT_FORM` | Replace form | Normally `False`. Use `True` only when intentionally discarding an unneeded draft form. |
| `FINALIZE_REVIEWED_METADATA` | Run finalization | Keep `False` until the spreadsheet is fully reviewed and saved; then set `True`. |
| `CONFIRM_FORM_REVIEW_COMPLETE` | Explicit confirmation | Keep `False` until review is complete; then set `True`. |

Channel discovery uses the FCS stain/alias field (`$PnS`) when present and the
detector field (`$PnN`) otherwise. Therefore generic detector names such as
`FL5-A` may correctly appear as analytical aliases such as `FITC-A`.

### 5.2 Automated pre-gating QC

Run the inventory/QC cells and review both displayed tables. The implementation
screens:

- time-dependent signal and flow-rate anomalies;
- detector saturation and margin events;
- cell-like and singlet acquisition proxies;
- single-color control strength;
- spillover-fit residuals; and
- negative/reference controls across runs.

Statuses are `pass`, `warning`, `fail`, or `not_evaluable`, with reason codes.
`not_evaluable` is not a pass. Before roles are assigned, role-dependent and
control-dependent checks may legitimately remain `not_evaluable`. Finalization
reruns QC after control review.

### 5.3 Draw P1 and P2

For each gate:

1. run the interactive cell;
2. click at least three vertices in order around the intended population;
3. close the interactive window to save the vertices;
4. inspect the inline overlay and retained fraction; and
5. redraw if the polygon or retention is not scientifically acceptable.

P1 identifies the cell-like population. P2 identifies singlets within P1.
Saved files include vertex workbooks, validation images, and a morphology
gating summary under `DATA_ROOT/gating/`.

## 6. Complete `cytoflow_data_input_form.xlsx`

The preprocessing notebook creates the form directly under `DATA_ROOT`.

### 6.1 Color meaning

| Color | Meaning | Action |
|---|---|---|
| Gray | Machine-derived or inventory field | Do not edit. |
| Blue | Pipeline-compatible default | Confirm; change only when experimental design requires it. |
| Yellow | Required user decision or review | Complete every applicable cell. |
| Green | Optional biological context | Complete when supported by records. |

Complete sheets in this order:

`Experiment → Samples → Panel → Controls → Automated QC → Comparisons → Analysis Settings`

### 6.2 `Experiment` sheet

| Field | User action | Allowed values |
|---|---|---|
| `experiment_id` | Do not edit | Machine-generated stable ID. |
| `display_name` | Confirm or edit | Human-readable text. |
| `description` | Optional | Concise experiment purpose/design. |
| `color_dimension` | Confirm | `2`, `3`, or `4`; must equal the reviewed fluorescence-channel count. |
| `response_channel` | Confirm | Exactly one reviewed fluorescence channel. |
| `reviewer` | Required | Name or initials of the scientist who checked the form. |
| `review_date` | Required | A real spreadsheet date, preferably `YYYY-MM-DD`. |
| `form_review_complete` | Required last step | Choose `Yes` only after every sheet has been reviewed. |
| `gate_1_vertices` | Confirm | Path relative to `DATA_ROOT`, normally `gating/gating_1_vertices.xlsx`. |
| `gate_2_vertices` | Confirm | Path relative to `DATA_ROOT`, normally `gating/gating_2_vertices.xlsx`. |
| `output_directory` | Confirm or edit | Relative experiment-local folder such as `notebook_analysis`; never a governed pipeline `runs/` folder. |

### 6.3 `Samples` sheet

One row represents one acquired FCS file.

| Column | User action | Allowed values and interpretation |
|---|---|---|
| `experiment_id` | Do not edit | Must match the Experiment sheet. |
| `sample_id` | Do not edit | Stable machine-generated identifier used by comparisons. |
| `fcs_file` | Do not edit | Path under `Samples/`. |
| `acquisition_folder` | Do not edit | Inventory location. |
| `raw_sample_name` | Do not edit | Original filename; numeric suffix validation uses this value when enabled. |
| `include_in_analysis` | Required | `Yes` includes the file in the core workflow; `No` keeps it registered but excludes it from core analysis. Controls needed for preprocessing normally remain `Yes`. |
| `sample_role` | Required for included non-control samples | Recommended values: `experimental_sample` for a treatment/sample; `comparison_control` for the matched comparison baseline. For samples assigned on the Controls sheet, leave blank or use the matching derived control role. |
| `control_type` | Do not edit here | Derived from the Controls sheet. |
| `biological_replicate` | Required for replicate inference | Independent replicate label, commonly `1`, `2`, `3`. Use the same value for a matched experiment/control pair. Leave blank for controls that are not inferential replicates. |
| `technical_replicate` | Review | Technical-repeat label if applicable; otherwise blank. Never substitute technical replicates for biological replicates. |
| `pairing_block` | Required for paired inference | Shared identifier such as `replicate_1` for the samples paired within one independent replicate. |
| `batch` | Optional | Acquisition or processing batch. |
| `plate` | Optional | Plate identifier. |
| `well` | Optional | Well identifier such as `B03`. |
| `instrument` | Usually machine-derived | Confirm instrument name; preserve acquisition evidence. |
| `instrument_serial` | Do not edit unless correcting from source record | Instrument serial number. |
| `acquisition_date` | Do not edit unless correcting from source record | Acquisition date. |
| `acquisition_start_time` | Do not edit unless correcting from source record | FCS start time. |
| `acquisition_end_time` | Do not edit unless correcting from source record | FCS end time. |
| `operator` | Optional | Operator name or initials. |
| `cell_line` | Optional | Cell line or biological system. |
| `construct` | Optional | Construct or circuit name. |
| `condition` | Required for inferential samples | Exact condition prefix used by the raw sample name when numeric-suffix replicate validation is enabled. Example: `NOR-A1.fcs` with replicate `1` requires condition `NOR-A`; `NAND-A1.fcs` requires `NAND-A`. |
| `event_count` | Do not edit | Acquisition event count. Events are never inferential replicates. |
| `sha256` | Do not edit | Source-file integrity hash. |
| `design_metadata_status` | Do not edit | Workflow review state. |
| `notes` | Optional | Concise source-supported context. |
| `metadata_review_status` | Required for every row | Choose `reviewed` after checking the row. |

Control roles derived during finalization are:

- `negative_control`
- `single_color_control`
- `two_color_control`
- `reference_control`
- `calibration_control`

Do not label an ordinary matched biological baseline as a negative control;
use `comparison_control` unless it truly is an unstained/negative control.

### 6.4 `Panel` sheet

Every detected channel row must be reviewed, including ignored channels.

| Column | User action | Options |
|---|---|---|
| `channel` | Do not edit | FCS event-column name. |
| `include_in_panel` | Confirm | `Yes` or `No`. |
| `panel_role` | Confirm | `input`, `response`, `morphology`, or `ignore`. |
| `reporter` | Optional | Fluorophore/reporter name. |
| `biological_meaning` | Optional | Input, construct, protein, or measurement meaning. |
| `review_status` | Required for every row | `confirmed`. |

Panel rules:

- Include exactly 2–4 fluorescence channels.
- Exactly one fluorescence channel must be `response`.
- Every remaining fluorescence channel must be `input`.
- Include every morphology axis used by P1/P2 as `morphology`.
- Mark unused channels `No` and `ignore`.

The number of input channels determines the analysis dimension automatically:
one input gives curves, two inputs give 2D heatmaps, and three inputs give 3D
heatmap panels.

### 6.5 `Controls` sheet

Make a decision for every registered sample.

| Column | User action | Options and rules |
|---|---|---|
| `include_as_control` | Required | `Yes` or `No`. |
| `sample_id` | Do not edit | Registered sample ID. |
| `raw_sample_name` | Do not edit | Original filename. |
| `control_type` | Required when included | `negative control`, `single color control`, `two color control`, `reference control`, `calibration control`, or `calibration beads`. |
| `source_channel` | Conditional | For a single-color control, the one fluorescence channel driven by that control. For a two-color control, the primary channel. Leave blank for a negative control. |
| `paired_channel` | Conditional | Second fluorescence channel for a two-color control; it must differ from `source_channel`. |
| `reference_group` | Optional | Shared cross-run/reference-control group label. |
| `review_status` | Required | `reviewed`. |
| `review_notes` | Optional | Rationale or source record. |

Minimum valid control coverage is exactly one negative control and exactly one
single-color control for every reviewed fluorescence channel. Two-color,
reference, and calibration controls are optional unless required by the design.

### 6.6 `Automated QC` sheet

This sheet is read-only. Review sample status, control status, individual
checks, reason codes, and notes. Do not convert `not_evaluable` to pass. If the
finalized control-aware rerun produces failures, investigate before analysis.

### 6.7 `Comparisons` sheet

Use one row for every experiment/control pair within one biological replicate.
Leave unused rows blank except for the prefilled experiment ID.

| Column | User action | Options and rules |
|---|---|---|
| `experiment_id` | Do not edit | Prefilled experiment ID. |
| `comparison_id` | Required | Unique identifier such as `nand_a_vs_nand_d__r1`. |
| `contrast_group` | Required | Shared identifier across replicate rows, such as `nand_a_vs_nand_d`. |
| `experiment_sample_id` | Required when resolved | Choose the exact sample ID from the Samples sheet/dropdown. |
| `control_sample_id` | Required when resolved | Choose the exact matched baseline ID. |
| `experiment_fcs_file` | Required when resolved | Choose the matching FCS file. This provides a deterministic check/repair path for stale IDs. |
| `control_fcs_file` | Required when resolved | Choose the matching control FCS file. |
| `biological_replicate` | Required when resolved | Must equal both paired sample rows. |
| `pairing_block` | Required when resolved | Must equal both paired sample rows. |
| `effect_direction` | Required | `activation` means experiment/control; `suppression` means control/experiment. Choose the direction that makes a biologically intended effect positive. |
| `display_label` | Required | Short plot label. |
| `inference_mode` | Required | `paired_biological_replicate` for valid independent pairs; `descriptive_only` when formal inference is not supported. |
| `multiple_testing_family` | Required when resolved | Group of hypotheses adjusted together by Benjamini-Hochberg, commonly the contrast group. |
| `resolution_status` | Required | `resolved`, `unresolved`, or `unresolved_missing_files`. |
| `source_label` | Recommended | Original experimental label or record key. |
| `notes` | Optional | Reason for unresolved status or design context. |

Resolved rows must contain exact sample IDs. Unresolved rows must leave sample
IDs blank and use `descriptive_only`. All rows in one paired contrast group
must use consistent direction, pairing, and testing-family definitions.

For three biological replicates, a contrast normally has three rows with the
same `contrast_group` and distinct replicate/pairing values.

### 6.8 `Analysis Settings` sheet

Keep fixed implementation choices unchanged unless a future release explicitly
supports alternatives.

| Section/key | Allowed values and guidance |
|---|---|
| `preprocessing.autofluorescence` | `negative_control_median` only. |
| `preprocessing.compensation` | `single_color_control_fit` only. |
| `preprocessing.transformation` | `fitted_logicle` only. |
| `preprocessing.preserve_negative_compensated_values` | `true` only. |
| `binning.input_scale` | `raw_linear_edges_transformed_to_logicle` only. |
| `binning.linear_edge_log10_minimum` | Lower raw-intensity decade, commonly `3`. |
| `binning.linear_edge_log10_maximum` | Upper raw-intensity decade, commonly `7`; must exceed the minimum. |
| `binning.edge_count` | Number of bin edges, commonly `9`; creates one fewer intervals. |
| `binning.minimum_event_count` | Minimum eligible events per sample/bin, commonly `10`. |
| `statistics.default_mode` | `descriptive_only_until_replicate_validation` or `paired_biological_replicate`. |
| `statistics.minimum_biological_replicates` | Integer at least `3`. |
| `statistics.bootstrap_iterations` | Integer at least `1000`; default `10000`. |
| `statistics.confidence_level` | Number strictly between `0` and `1`; default `0.95`. |
| `statistics.multiple_testing_method` | `benjamini_hochberg` only. |
| `statistics.fdr_alpha` | Number strictly between `0` and `1`; default `0.05`. |
| `statistics.numeric_suffix_is_biological_replicate` | `true` only after confirming labels such as `A1/A2/A3` are independent biological replicates; otherwise `false`. Current paired mode requires `true`. |
| `reporting.export_excel` | `true` or `false`. |
| `reporting.export_png` | `true` or `false`. |
| `reporting.export_html` | `true` or `false`. |
| `reporting.canonical_event_format` | `parquet` only. |
| `random_seeds.pipeline` | Fixed integer seed. |
| `random_seeds.compensation_downsampling` | Fixed integer seed. |
| `random_seeds.bootstrap` | Fixed integer seed. |
| `cotransfection.enabled` | `true` or `false`. |
| `cotransfection.axisChannels.x/y/z` | Exact reviewed fluorescence input-channel names. Required when enabled. |
| `cotransfection.ratioFiles.y/z` | Ratio-library paths relative to `DATA_ROOT`. Required when enabled. |
| `cotransfection.baseMultipliers.x/y/z` | Positive design-specific numeric multipliers. |
| `cotransfection.tubeRadius` | Positive slice radius; default `0.05`. |
| `cotransfection.curvePoints` | Positive integer curve resolution; default `1000`. |
| `circuit_optimization.enabled` | `true` or `false`. Enable only after condition/truth-table review. |
| `circuit_optimization.condition_targets.<condition>` | Boolean target `0` or `1` for each condition. NAND A/B/C/D defaults are `0/1/1/1`; NOR defaults are `0/0/0/1`. |
| `circuit_optimization.low_condition` | Condition defining intended low output. |
| `circuit_optimization.reference_high_condition` | Condition defining reference high output. |
| `circuit_optimization.normalization_quantiles` | Two values such as `[0.05, 0.95]`. |
| `circuit_optimization.minimum_expression_bins` | Positive integer; default `3`. |
| `circuit_optimization.practical_rmse_margin` | Nonnegative practical-equivalence margin; default `0.05`. |

### 6.9 `Data Lineage` sheet

Do not edit. It binds the form to the current Samples inventory using the
experiment ID, dataset hash, source folder, file count, event count, and channel
signature count. Regenerate the form if the `Samples/` contents change.

## 7. Finalize reviewed metadata

After saving and closing the spreadsheet:

1. return to Workbook 1;
2. set `FINALIZE_REVIEWED_METADATA = True`;
3. set `CONFIRM_FORM_REVIEW_COMPLETE = True`; and
4. rerun the finalization cell.

Finalization:

- preserves machine fields and verifies hashes;
- derives control roles from the Controls sheet;
- reconciles a stale comparison ID only when its FCS filename maps to exactly
  one registered sample;
- reruns control-aware QC;
- validates the panel, gates, comparisons, replicate design, and optional ratio
  files; and
- writes formal notebook metadata under `DATA_ROOT/metadata/`.

Expected files:

```text
DATA_ROOT/metadata/
  experiment.yaml
  samples.csv
  comparisons.csv
  controls.csv
  metadata_finalization_report.json
```

The finalization report records every deterministic identifier correction.
Ambiguous filenames are rejected rather than guessed.

## 8. Workbook 2: unified experiment analysis

Open `notebooks/02_cytoflow_unified_experiment_analysis.ipynb` and edit its
single settings cell.

| Setting | Normal value |
|---|---|
| `DATA_ROOT` | Same experiment folder used in Workbook 1. |
| `EXPERIMENT_CONFIG` | `DATA_ROOT / 'metadata' / 'experiment.yaml'`. |
| `CONFIG_ENVIRONMENT` | `{'CYTOFLOW_DATA_ROOT': str(DATA_ROOT)}`. |
| `OUTPUT_FOLDER` | `DATA_ROOT / 'notebook_analysis'`. |
| `REPLACE_EXISTING_NOTEBOOK_OUTPUTS` | Normally `False`; use `True` only for an intentional refresh. |
| `CHECK_DATA_FILES_AND_HASHES` | Keep `True` for analysis. |
| `RUN_ANALYSIS` | `False` for validation-only review; `True` to execute. |

Run the notebook in order. Before execution, confirm:

- color count and input dimension;
- exact fluorescence/input/response channels;
- analysis sample count;
- resolved and unresolved comparison counts;
- statistics mode;
- co-transfection status; and
- `event_counts_are_inferential_replicates` is `False`.

The shared workflow performs morphology gating, autofluorescence subtraction,
logicle transformation, compensation, dimension-specific binning, descriptive
surfaces, biological-replicate inference, standardized figures, optional
co-transfection slicing, and optional circuit optimization.

## 9. Interpret standardized outputs

For four-color PB450/APC-A750/ECD/FITC panels:

- x-axis: PB450-A;
- y-axis: APC-A750-A;
- panel axis: ECD-A;
- response/color: FITC-A.

Every heatmap uses the approved Matplotlib `jet` palette: dark blue, blue,
cyan, green, yellow, orange, then red. Fluorescence x/y coordinates use the
fitted logicle transforms, while their visible tick labels remain linear
scientific values.

Fold-change figures use fold change itself for both the color coordinates and
the colorbar labels; both are linear and 1 means no change. Separate replicate
panels are descriptive; stars show the across-replicate BH-adjusted result:

- `*`: q ≤ 0.05
- `**`: q ≤ 0.01
- `***`: q ≤ 0.001

Descriptive intensity color positions are logicle-transformed, while the
colorbar labels show linear intensity in scientific notation. Heatmaps have
no white cell grids.

The complete configured bin/panel grid is retained. Missing cells use dark
navy (`#00133d`): `NA` means absent or non-finite and `n<min` means below the
minimum-event threshold. Rendering raises an explicit error when a requested
figure has no eligible finite values. The reason-coded omission tables remain
the authoritative record; the cell labels are compact review aids only.

Inference uses one paired contrast per independent biological replicate and
bin. Events, pixels, technical repeats, and bins are never treated as
independent biological replicates.

## 10. Workbook 3: optional 3D scatter plots

Use this notebook for a spreadsheet-defined list of standardized individual
cleaned-event tables. One included sample is valid. The supplied example plots
biological replicate 1 of NAND-A, NAND-B, NAND-C, and NAND-D. Each point retains
one event's measured fluorescence values and source event ID.

### 10.1 Fill `optional_3d_visualization/sample_list.xlsx`

| Column | Options |
|---|---|
| `include` | `yes`, `true`, `1`, `include`, or blank to include; `no`, `false`, `0`, or `exclude` to skip. |
| `sample_name` | Required unique display/output name. |
| `file_path` | Required CSV, TSV, Parquet, or XLSX path; relative paths start at the workbook folder. |
| `sheet_name` | Worksheet name or zero-based index; blank defaults to `0`. |
| `filter_column`, `filter_value` | Optional selector when samples share one table. |
| `sample_id`, `condition`, `biological_replicate` | Optional declarations checked against source event metadata when present. |

### 10.2 Central 3D settings

| Setting | Guidance |
|---|---|
| `input_kind` | `cleaned_events`: one row per event. |
| `x_column`, `y_column`, `z_column`, `color_column` | One assignment for the complete list; the example uses PB450-A, APC-A750-A, ECD-A, and FITC-A. |
| `x_min`…`z_max` | Common raw spatial limits. The example uses saved logicle negative lower bounds and the current heatmap upper limit, `1e7`. |
| `color_min`, `color_max` | Fixed shared raw limits, or blank for one pooled range across all source events before sampling. |
| `colormap`, `color_scale` | The current heatmap defaults are `jet` and `log`; linear/logicle colors are configurable. |
| `scale_file` | One saved logicle-parameter file shared by all samples. |
| `random_seed`, `max_points_per_sample` | Deterministic original-event selection. The example displays 15000 per sample; `0` displays all finite events. |
| `scale_toggles` | Adds independent fixed/adaptive axis and color menus to HTML. |
| `plotly_js` | `inline` for self-contained HTML or `cdn` for smaller internet-dependent HTML. |

All list members use the same logicle transforms, colormap/colorscale, limits,
labels, fonts, marker formatting, and camera. The example follows the current
batch heatmap's a.u. labels, bold scientific ticks, base font size 12, and PNG
DPI 200. Static PNG/PDF figures use the fixed ranges.
HTML adaptive axes are sample-specific, while adaptive color limits are one
range calculated across the complete list, so colors remain comparable. The
workflow writes PNG, PDF, HTML, exact plotted-event tables with source IDs,
per-sample JSON, a gallery, a summary CSV, and a hashed batch manifest.
Nonpositive FITC-A values remain visible in dark navy when log colors are
selected. These are descriptive individual-event plots; event counts are
never treated as biological replicate counts.

## 11. Troubleshooting

### Selected fluorescence channels were not detected

Restart the kernel and verify the displayed candidates. The current API uses
`$PnS` aliases before `$PnN` detector IDs. Spell explicit channels exactly as
displayed.

### Comparison refers to an unknown sample ID

Choose IDs from the comparison dropdowns and ensure the FCS columns match.
Current finalization can repair a stale ID only through one unique FCS match.

### Filename prefix conflicts with condition metadata

When numeric suffixes represent biological replicates, the filename prefix and
condition must match case-insensitively. For example:

- `NOR-A1.fcs`, replicate `1`, condition `NOR-A`
- `NAND-B3.fcs`, replicate `3`, condition `NAND-B`

Do not copy NAND condition labels into a NOR experiment.

### Data-validation extension warning

API 0.5.0 suppresses openpyxl's irrelevant warning during read-only form
loading. Restart the kernel to load the current API file.

### Existing output directory is non-empty

Choose a new `OUTPUT_FOLDER`, archive the existing exploratory output, or set
the replacement/resume switch only when an intentional refresh is appropriate.

### QC has warnings or failures

Read the reason-coded tables. Do not disable QC or reinterpret `not_evaluable`
as pass. Correct acquisition/control metadata or document the limitation before
analysis.

## 12. Release integrity and promotion boundary

Verify the extracted files when transferring the release:

```bash
shasum -a 256 -c SHA256SUMS
```

Archive the release version, reviewed form, finalized metadata, gates, QC
tables, source FCS hashes, analysis outputs, and analyst/date.

Rerun through the governed lab pipeline before using results for a formal lab
record, final cross-run comparison, manuscript claim, or production ratio
selection. The lab pipeline must independently establish ingestion custody,
approved gates, immutable execution, and provenance verification.
