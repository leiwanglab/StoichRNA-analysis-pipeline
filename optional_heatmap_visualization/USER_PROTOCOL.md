# User protocol: processed heatmaps

For a new main-workflow analysis, first call `prepare_heatmap_inputs` from the
same notebook API facade with the analysis output folder and a new destination
outside that analysis. It generates the processed dataset, saved axis transforms,
and `sample_list.xlsx` used below. For example:

```python
inputs = prepare_heatmap_inputs(main_result.output_path, output_path="new_heatmap_inputs", mode="both")
SAMPLE_LIST_FILE = inputs.sample_list
```

The pipeline equivalent is `cytoflow-pipeline heatmap-inputs /path/to/main_analysis
--output new_heatmap_inputs`. Use `--mode fluorescence` when paired inference
was disabled. A common reference is inferred only from unambiguous saved
comparisons; otherwise specify `reference_condition` / `--reference-condition`.
The exporter uses measured expression datasets rather than co-transfection predictions.

1. Open `sample_list.xlsx`. In **Samples**, keep or replace the NAND example
   rows. Each included row selects one processed sample or condition. Paths
   start at the spreadsheet folder. A combined table can be selected by
   `filter_column` and `filter_value`; separate files need no filter.
2. In **Settings**, choose `fluorescence`, `fold_change`, or `both`. Match the
   bin, response, replicate, and count columns to your processed table.
   Use the supplied settings unchanged for the NAND examples.
3. Set `expected_replicates` to your biological replicate IDs. The examples
   use `["1", "2", "3"]`. Keep the minimum count at 10 for this dataset.
   Every replicate must meet it in each displayed mean bin.
4. For paired ratios calculated from intensity, include the reference row and
   name it in `reference_sample`. The supplied suppression direction is
   `reference_over_sample`, so each paired ratio is NAND-D / condition.
   NAND-D/D is a baseline rather than an independent contrast. To plot just
   one sample's existing fold-change dataset, set `fold_change_column` to its
   processed ratio column and use `mode=fold_change`.
5. Choose one palette and color scale per heatmap type. The examples use jet
   (blue low, red high) and log colors. Min/max are in original units. Leaving
   them blank chooses one pooled range across all four conditions. Enter fixed
   min/max when comparing different spreadsheets or repeat runs with changed
   sample lists. Log colors require positive values; use linear for zero or
   negative fluorescence.
6. Review **Bin labels**. It controls the same axes and panel layout for all
   samples. Labels must match the saved processed bin definitions. The NAND
   example uses PB450/APC numeric fluorescence axes and nine ECD-A
   expression intervals in the panels. The axes use saved logicle transforms,
   decade major labels, and unlabeled minor ticks. Axis labels are independent
   of bin centers; exact bin intervals remain in HTML hover text. `a.u.` means
   instrument-relative intensity. For new numeric axes, set `x_bin_edges` and
   `y_bin_edges` to raw saved boundaries (JSON arrays), and set the axis scale.
   Logicle axes require the saved `axis_scale_file` and channel names. Use
   `x_axis_scale=bin` / `y_axis_scale=bin` for categorical axes.
   Its `fold_change_column=fold_change`
   reads the saved expression-level paired ratios.
   Set `panel_bin_upper_limits` to the raw upper boundaries in panel order.
   ECD-A titles show these upper bounds; the panels still represent individual
   intervals, rather than cumulative ranges.
   Read **Guide** for the source and aggregation definitions. Save the file.
7. Open `../cytoflow_processed_heatmap_visualization.ipynb` in the project
   environment and choose **Restart Kernel and Run All Cells**. In the portable
   Jupyter API release, open `notebooks/04_cytoflow_processed_heatmaps.ipynb`.
   Its adjacent API file already includes the implementation. JupyterLab 4 and
   Notebook 7 can open the notebook; it uses nbformat 4.5 and standard Python
   cells. Notebook dropdowns use optional `ipywidgets`; HTML controls need no
   notebook extension and work offline.
8. In the notebook's Central settings, select the workbook and a new empty
   output directory. `HEATMAP_MODE=None` follows the workbook. Set
   `DISPLAY_FIGURES=False` for a long list if desired. Run all cells.
   Choose X/Y/ECD-A limits from 10³, 10⁴, 10⁵, 10⁶, or 10⁷ in the dropdowns.
   The default is 10⁷ on all three dimensions. Click **Generate selected limits**
   to export that view; each subsequent batch goes to a new timestamped folder.
   If widgets are unavailable, edit `UPPER_LIMITS` in the settings cell.
   The workbook's `x_upper_limit`, `y_upper_limit`, and `z_upper_limit` settings
   are also supported by the API and CLI. These are display controls: exported
   means, completeness, and pooled color limits retain the full configured grid.
9. Review the summary: all samples within each heatmap type must have identical
   `vmin` and `vmax`. `complete_bins` reports valid means. Incomplete bins remain
   dark navy (`#00133d`) with one legend key. `label_missing=yes` adds individual `NA` labels.
   Missing values remain `NA` in the tables. `below_vmin` and `above_vmax`
   report colors saturated by fixed limits.
10. Compare PNG/PDF figures, or open HTML for hover values. `plotly_js=inline`
    works offline. Archive the workbook, processed inputs, figures, value and
    summary CSVs, and `heatmap_batch_manifest.json` together. Input/output hashes
    and resolved shared limits are recorded in the manifest.
    Open the output folder's `index.html` to apply one selection to every sample.
    The gallery starts with interactive figures and synchronized limits;
    subplot sizes and text proportions stay fixed when limits change.
    **Show saved PNGs** restores the original exported views. Each individual
    HTML also has dropdowns. X/Y limits crop the displayed fluorescence range;
    the ECD-A limit includes bins whose upper bound is at or below the selection.
    Their saved values and shared color scales stay unchanged. Use the notebook
    Generate button to save new PNG/PDF exports for a chosen view.

The notebook follows the [Jupyter nbformat 4.5 schema](https://github.com/jupyter/nbformat/blob/main/nbformat/v4/nbformat.v4.schema.json)
and can execute with the standard [NBClient API](https://github.com/jupyter/nbclient/blob/main/docs/client.rst).

The pipeline equivalent is:

```bash
cytoflow-pipeline heatmaps cleaned_analysis/optional_heatmap_visualization/sample_list.xlsx \
  --output outputs/my_heatmaps --mode both
```

For example, add `--x-upper-limit 1e5 --y-upper-limit 1e6 --z-upper-limit 1e4`
to export a cropped view with the same full-grid color limits.

If a row is rejected, check paths, selectors, column names, replicate IDs, and
duplicate replicate/bin rows. If all bins are incomplete, inspect counts and
replicate coverage in the processed input; do not change missing cells to zero.
Do not write figures inside a completed immutable pipeline run. Use a separate
derivative output folder.
