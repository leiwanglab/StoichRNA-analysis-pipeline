# Operating procedure — co-transfection ratio scan

## Before you start

1. The experiment has been through `notebooks/02_cytoflow_unified_experiment_analysis.ipynb`.
2. Its Controls sheet declares a **two-colour control** for each axis pair: a tube
   with both markers co-delivered 1:1. The scan fits its ratio reference from these.
3. Its Comparisons sheet pairs each experiment sample with its control.
4. You know which marker is the **reference axis**. The other two carry the designed
   ratios.

## Steps

1. **Write the ratio design table.** Copy `ratio_scan_template.xlsx`. One row per
   designed ratio: `parts` is the label you will see on figures, `fold_change` the
   positive multiplier. Use one file for both ratio axes unless they were titrated
   differently.

2. **Check the run is readable.** From the module folder:

       python -c "from cotransfection_from_run import control_table; print(control_table('RUN_DIR'))"

   You should see your controls with `two color control` rows carrying both
   `channel_x` and `channel_y`. If none appear, stop — the scan cannot fit a
   reference, and adding controls means re-finalizing metadata, not editing here.

3. **Run the scan**, naming the three axes and the response channel:

       python cotransfection_from_run.py RUN_DIR --x <reference> --y <ratio axis 1> --z <ratio axis 2> --response <output> --ratios ratio_scan_template.xlsx --output scan_out

   Use a new, empty output folder each time.

4. **Read `cotransfection_retention_summary.xlsx` first.** It says how many cells each
   design captured. A design that caught few cells still produces a fold change, and
   that number should not be reported. Widen `--tube-radius` if retention is poor
   everywhere, and say in the methods what you used.

5. **Then read `cotransfection_foldchange.xlsx`.** One row per design, bin and pair,
   with the t statistic, the FDR-adjusted p value and both event counts. Bins below
   `--min-bin-count` are excluded.

6. **Check `slicing_qc/`** for at least a few designs — pass `--plot-all-designs` to
   get them all. This is where a slice that missed the cell cloud becomes obvious.

## What to report

The reference axis and the two ratio axes; the design table; the tube radius and the
minimum bin count; the two-colour controls that set the reference, and the fitted
slopes, which are printed during the run and saved under `two_color_fits/`.

State that the ratios are designed transfection ratios, not ratios measured per cell.
That is the distinction between this analysis and `../trajectory_sampling/`, and it
changes what a reader may conclude from the number.

## If it stops

**"this run declares no two-colour controls"** — the Controls sheet has no
`two color control` rows. Add them and re-finalize the metadata.

**"no saved logicle for [...]"** — a channel you named is not in
`notebook_analysis/gating/logicle_parameters.json`. Check the spelling against
`python ../trajectory_sampling/trajectory_sampling.py RUN_DIR --describe`.

**"Clean two-color control data not found"** — the clean-data workbook is missing for
a control tube. These are written by Notebook 02 and named after the FCS file.

**A `RuntimeWarning` about `tight_layout`** — expected; see the README. The run
continues and only the retention-heatmap spacing is affected.
