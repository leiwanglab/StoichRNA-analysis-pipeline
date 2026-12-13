# Operating procedure — co-transfection ratio scan

## Before you start

1. The experiment has been through `notebooks/02_cytoflow_unified_experiment_analysis.ipynb`.
2. Its Controls sheet declares **two-colour controls** (both markers co-delivered 1:1)
   linking the reference marker with each of the two ratio markers. The design lines
   are fitted from these.
3. Its Comparisons sheet pairs each experiment sample with its control within each
   biological replicate. One EXP may appear against several controls.
4. You know which marker is the **reference axis** and what base multipliers the
   transfection used.

## Steps

1. **Write the ratio design table.** Copy `ratio_scan_template.xlsx`. One row per
   designed ratio: `parts` is the label you will see on figures, `fold_change` the
   positive multiplier. Use one file for both ratio axes unless they were titrated
   differently. Keeping it in the experiment folder is convenient: relative paths are
   read from there.

2. **Open notebook 06** and fill in the settings cell: `RUN_DIR`, `AXIS_CHANNELS`,
   `RATIO_FILES`, `BASE_MULTIPLIERS`, `TUBE_RADIUS`.

3. **Run the check cell.** It lists the comparisons that will be scored and the
   controls, and stops at once if a two-colour control linking x with y or x with z is
   missing, if an axis is not an input channel, or if a design file is missing. Fix
   the metadata (Controls sheet, then re-finalize) rather than working around it.

4. **Run the scan.** Several minutes. Each run needs a new or empty output folder; set
   `REPLACE_OUTPUT = True` only to overwrite an earlier scan on purpose.

5. **Read retention first** (`cotransfection_retention_summary.xlsx`). A design that
   caught few cells still produces a number. Widen `TUBE_RADIUS` if retention is poor
   everywhere, and say what you used.

6. **Then read the replicate-level results** (`cotransfection_replicate_inference.xlsx`,
   sheet `inferential_results`): per contrast group, design and reference bin, the
   geometric-mean fold change across biological replicate pairs, its CI, and the
   BH-adjusted p value from the replicate-level test. `omitted_bins` gives the reason
   for every bin that was not tested.

7. **Truth tables:** use the worst-case cell. A design is as good as its weakest
   comparison (the minimum across contrast groups), not the average.

8. **Check `slicing_qc/`** for a few designs (set `PLOT_ALL_DESIGNS = True` for all).
   This is where a slice that missed the cell cloud becomes obvious.

## What to report

The reference axis and the two ratio axes; the design table; the base multipliers,
tube radius and reference-axis grid; the two-colour controls and their fitted slopes
(printed during the run, saved under `two_color_fits/`). `scan_settings.json` records
them all. Fold changes are geometric means across biological replicate pairs; p values
are replicate-level, BH-adjusted within each contrast group.

State that the ratios are designed transfection ratios, not ratios measured per cell.
That is the distinction between this analysis and `../trajectory_sampling/`.

## If it stops

**"no two-colour control for X + Y"**: add that control on the Controls sheet and
re-finalize the metadata, or choose a reference axis the controls do link.

**"axis channels ... must be three different input channels"**: check the spelling
against the run's input channels (printed in the message).

**"... is not empty"**: choose a new output folder, or set `REPLACE_OUTPUT = True`.

**"no clean-data workbook ... for [...]"**: those samples were not included in
Notebook 02; include them and re-run it.

**"different samples share one FCS file name"**: rename the FCS files so each name is
unique, then re-run Notebook 02.

**A `RuntimeWarning` about a retention heatmap's layout**: expected; see the README.
