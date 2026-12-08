# User protocol: individual-event 3D scatter plots

## 1. Review the supplied example

Open `sample_list.xlsx`. Its four included rows select biological replicate 1
of NAND-A, NAND-B, NAND-C, and NAND-D. Each source file contains individual
cleaned events with their original compensated fluorescence values and IDs.

## 2. Edit the sample list

Keep the headers in `Samples`. Use one row per biological replicate, a unique
`sample_name`, `include=yes`, and the path to its cleaned event table. One
included row is valid. Optional identity fields are checked against source
metadata. If a table contains multiple replicates, use `filter_column` and
`filter_value` to select the requested replicate.

Parquet, CSV, TSV, and XLSX inputs are supported. Relative paths start at the
workbook folder. `sheet_name` applies only to XLSX.

## 3. Review the shared Settings

The current example follows the current batch heatmap configuration:

| Role/setting | Example |
|---|---|
| X | `PB450-A_comp` |
| Y | `APC-A750-A_comp` |
| Z | `ECD-A_comp` |
| Color | `FITC-A_comp` |
| Axes | Saved logicle transforms; negative lower bounds and upper limit 10⁷ |
| Colormap | `jet` |
| Color scale | `log` |
| Color min/max | Blank: one pooled positive range across all source events |
| Formatting | Bold scientific-notation labels, font size 12, DPI 200 |

All samples use exactly the same Settings. `color_scale` can also be `linear`
or `logicle`; axis geometry always uses the saved logicle transforms. Specify
fixed color limits when comparing separately generated lists. Log color
limits must be positive.

The `scale_file` must contain parameters saved by the standardized workflow
for the selected channels. The example uses the same saved parameters as the
current heatmap dataset. Saved logicle transforms clip values outside their
fitted domain for display; original values remain in event tables and hover.

## 4. Choose the event display count

The example uses `max_points_per_sample=15000` for responsive 3D plots. This
selects original events with a reproducible seed. Set the value to `0` for all
finite events. Selection depends on the sample name and seed and is stable
when spreadsheet rows are reordered. Color limits are calculated before this
selection, so downsampling does not change the shared scale.

Zero or negative FITC-A events remain visible as dark-navy points in log color
mode. Their actual fluorescence values are available in hover information.

## 5. Run the notebook or pipeline

Activate the project environment and start JupyterLab:

```bash
conda activate cf
cd /path/to/cytoflow
jupyter lab
```

Open `cleaned_analysis/cytoflow_beginner_3d_scatter_visualization.ipynb`.
Set `SAMPLE_LIST_FILE` and choose a new empty `OUTPUT_PATH`. Run all cells.
The default output is `cleaned_analysis/outputs/3d_scatter_replicate1`.
Choose another folder when rerunning the included example.

The portable Jupyter API 0.5.0 notebook runs the same workflow. For pipeline
execution, use:

```bash
cytoflow-pipeline scatter3d path/to/sample_list.xlsx \
  --output path/to/new-empty-output
```

## 6. Review the saved figures and identities

Compare the static PNG/PDF figures. Open `3d_scatter_gallery.html` to inspect
all samples, or open an individual HTML file. Drag to rotate, scroll to zoom,
and hover for original fluorescence values and event IDs.

- **Axes — Fixed** restores the shared spatial limits.
- **Axes — Adaptive** fits that sample's displayed event cloud.
- **Colors — Fixed** restores the batch's configured or pooled limits.
- **Colors — Adaptive** uses the shared full-list observed range.

With blank color limits, Fixed and Adaptive colors use the same pooled range.
The distinction becomes visible when fixed min/max values are entered. Color
controls retain the same limits across samples and leave neutral points dark
navy. Use Fixed axes when comparing plots.

The summary records finite events, displayed events, source identity, and
neutral-event counts. Each `*_plotted_events.parquet` file contains the exact
displayed events and their source IDs. The batch manifest records all shared
settings and input/output hashes.

## 7. Archive the reproducibility record

Keep the workbook, source event tables, saved logicle parameters, provenance,
summary, batch manifest, plotted-event tables, settings JSON, and figures.
Record the API version, analyst, date, and purpose. Event counts are not
independent biological replicate counts.

## Troubleshooting

- **Output folder contains files:** choose a new empty folder.
- **Sample identity mismatch:** correct replicate/sample fields or selection.
- **Missing event columns:** use the standardized compensated event table and
  match column names exactly.
- **Log color limits include zero:** enter positive limits, or select linear
  or logicle colors.
- **Slow HTML:** lower the display count. Full event files remain available.
- **File not found:** resolve paths relative to the spreadsheet folder.
