# Methods — ratio trajectory sampling

Draft for the StoichRNA manuscript. Covers the Figure 2 and Figure 4 trajectory panels.
See the note at the end: Figure 4 does not currently apply the calibration step described
in §4 and must be re-run before this text is accurate for it.

## 1. Single-cell preprocessing

Events were compensated and gated on forward/side scatter and FSC-W/FSC-H as described
for the primary analysis, then transformed with a fitted biexponential (logicle) scale per
channel. All downstream summaries use the logicle-transformed response unless stated.

## 2. Two-dimensional binning

Cells were assigned to bins on the two transfection markers using their *compensated*
(pre-transform) intensities and half-decade edges spanning 10^3 to 10^7, with open
underflow and overflow bins at each end (`np.digitize`). For the three-marker 293T
experiments a third marker forms a panel dimension and bins are indexed in three
dimensions. Bin widths are the pipeline default and are reported because the summary in
§5 is not invariant to them (§7).

## 3. Per-bin response and fold change

Within each bin, for each sample, the response (mNeonGreen, FITC-A) was summarised as the
**mean of the logicle-transformed values**, then inverse-transformed to linear units. This
is the laboratory's standard convention. It behaves as a geometric mean above ~10^4 on
FITC-A, where the transform is log-like, and closer to an arithmetic mean in dim bins,
which is the conservative direction for suppression. It is not the arithmetic mean of the
linear response.

Fold change per bin per biological replicate was computed as control/experiment for
suppression systems and experiment/control for activation systems. A bin was treated as
invalid, and set to NaN, where either condition's linear response was non-finite or not
greater than zero; such bins arise where background subtraction drives a response to or
below zero. A bin entered the analysis only when **all three biological replicates were
valid**, matching the completeness rule used when rendering the heatmaps.

Bins in the underflow index on either marker axis were additionally excluded. These
contain cells that received essentially no marker, whose near-zero denominators produce
arbitrarily large fold changes.

## 4. Trajectories

Because both marker axes are logarithmic, the set of bins at a fixed marker ratio forms a
diagonal of the bin grid. For a bin at indices (i, j) the ratio is

    log10(ratio) = w * (j - i) - c

where w is the bin width in decades (0.5) and c is a calibration offset.

c is the log10 intensity ratio at which the two markers are equimolar, measured from a
two-colour control: a 1:1 co-transfection of the two markers, fitted by orthogonal
distance regression after local-outlier-factor removal and density-equalised
downsampling. It absorbs the difference in detected signal per molecule between the two
fluorophores, which is not otherwise separable from a difference in stoichiometry.

Whether c is applied depends on what is being compared, because a control tube is itself
subject to the same preparation variability as any other tube; within a single experiment
we measured 0.26 decades of marker-ratio difference between an experiment and its own
control at identical chemistry and mix.

 - **Within an experiment, where each arm has its own chemistry-matched two-colour
   control, c is applied.** This is the case for the comparison of UTP and pseudo-UTP
   transcription (Figure 4), run on one day from one preparation with one set of markers
   and a matched control for each arm (c = +0.09 and +0.53 decades respectively).
   Calibration is necessary there: the two arms' optima differ by a full decade in raw
   intensity ratio, of which 0.44 decades is marker brightness, leaving a 0.56 decade
   (3.6-fold) difference in stoichiometry.
 - **Between experiments, c is not applied**, and ratios are reported on the instrument's
   own intensity axes, matching the rendered heatmaps so that a trajectory can be traced
   directly on the corresponding heatmap panel. Ratios reported this way are intensity
   ratios and are not compared numerically between experiments.

For the CasE systems (Figure 2) the offsets are small relative to the grid (-0.06 to
+0.17 decades, all within w/2) and every trajectory falls on the same diagonal either
way, so those results are unchanged by the choice.

A target ratio was mapped to the nearest available diagonal. The grid therefore resolves a
ratio only to +/- w/2 (+/- 0.25 decades), and the diagonal actually used is reported for
every bar.

Trajectories were taken as each system's own optimal ratio. Where an optimum moved with
an analysis choice, the trajectory was pinned to a stated value and labelled as pinned:
CasE DNA (Figure 2) is pinned to 1:4, which lies on the same diagonal as its fitted
optimum of 1:2.5 and so leaves its value unchanged, because the fitted optimum moves with
the expression percentile used (1:2.5, 1:4.2 and 1:5.2 for the top 100%, 50% and 25% of
transfected cells). Figure 4 uses no pinned trajectories; once calibrated, both arms
resolve a single interior optimum.

## 5. Trajectory summary

For each trajectory, replicates were averaged **within** each bin -- as a geometric mean,
matching the pipeline, which reports a bin as 2 ** mean(log2 fold change) -- and the
trajectory's value taken as the **maximum over bins** on that diagonal. The three
replicate values at that winning bin are plotted as points, and the error bar is the
standard error on the log scale, back-transformed, so it is asymmetric in linear units.

Averaging within a bin before maximising is required for the value to correspond to a
single bin of the rendered heatmap. The alternative — taking each replicate's own best
bin and averaging those — yields a number belonging to no single bin and shifts results in
both directions (for CasE, 81x versus 87x at one trajectory and 25.9x versus 20.8x at
another).

## 6. Illustration panel

The scatter panel shows single cells from one representative transfection on the same
logicle marker axes used for gating, with each sampled trajectory drawn as a band of
+/- w/2. On logicle a fixed ratio is a straight diagonal only in the log-like upper
decades and bends where the scale turns linear, so the bands are drawn as curves. It is illustrative:
it carries no fold-change information and no quantity in it is propagated to the
quantitative panel.

## 7. Reported limitations

Because the trajectory value is a maximum over bins, it increases with the number of bins
sampled. Halving the bin width in this dataset raised an observed peak from 7.97x to
9.46x; at constant cells-per-bin it plateaued near 0.25 decades, indicating that the gain
from 0.5 to 0.25 decades reflects resolution and further subdivision reflects selection of
the upper tail. All reported trajectory values therefore refer to the half-decade grid and
are not comparable to values computed on a different grid.

## 8. Ratio calibration

Ratios were converted to molar equivalents using a two-colour control in which both
markers are co-delivered at 1:1. The equimolar intensity ratio was estimated by orthogonal
distance regression in logicle space after local-outlier-factor filtering and
density-equalised downsampling, then subtracted from every log10 ratio. Offsets were
-0.059, +0.165 and +0.070 log10 for the DNA, UTP-mRNA and pseudo-UTP-mRNA systems,
agreeing with an independent median estimate to within 0.014. Because each experiment uses
its own control, ratios are comparable between systems within an experiment but not
between experiments.

## 9. Statistical analysis

Three biological replicates per experiment. The replicate is the unit of analysis:
single-cell data were reduced to one value per bin per replicate before any summary.

Bins were log10-spaced: half-decade bins from 10^3 to 10^7 for lattices and heatmaps,
0.25-decade ratio bins with 0.5-decade dose bins for trajectory profiles. Bins with fewer
than 10 events (lattices) or 20 events (profiles) were dropped, and a ratio bin entered a
profile only with at least 150 cells per replicate.

Replicates are combined on the log scale throughout: a bin's value is the mean of the
three replicates' log2 fold changes, back-transformed, i.e. a geometric mean. This is what
the pipeline reports (`mean_directional_fold_change` equals 2 ** the mean log2 fold
change), and the trajectory bars use the same convention so a bar can be read off the
rendered heatmap. Bar error bars are standard errors on the log scale, back-transformed,
so they are asymmetric in linear units, with individual replicates overlaid.

Per-bin inference is a one-sample t test on the paired directional log2 contrasts
(df = 2), with p values FDR-controlled at alpha = 0.05; bins with fewer than three
biological replicates are reported descriptively and not tested. Confidence intervals in
that report are bootstrap intervals (10,000 resamples).

Optimal ratios were determined independently in each replicate, and replicates whose
optimum fell at the edge of the sampled window were flagged rather than extrapolated.
Optima and peak fold changes are reported as means with 95% t intervals on the log10
scale, back-transformed; with three replicates the variance has two degrees of freedom, so
t = 4.30 rather than 1.96. Systems were compared by Welch's t test on log10 values with
Holm-Bonferroni correction. Chemistry and cell-type transfer used weighted least squares
on log2 fold change with ratio-bin and dose-bin terms, weighted by cell count so dose
composition could not confound the profile; profiles were compared by the slope of one
regressed on the other. Gate performance was scored as 1 - RMS deviation of rescaled state
means from the ideal truth table, with no inferential test applied.

Analyses used Python 3.12 with NumPy 2.2.6, pandas 2.3.3, SciPy 1.16.3 and Cytoflow 1.3.2.
