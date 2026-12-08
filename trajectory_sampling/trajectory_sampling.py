"""Ratio trajectory sampling, read off a finished run's heatmap bins.

A trajectory is the set of bins at one fixed marker ratio. Because both marker axes
are logarithmic, those bins form a diagonal of the bin grid: for a bin at indices
(i, j) on the x and y marker axes,

    log10(ratio y:x) = w * (j - i) - c

where w is the bin width in decades and c is the two-colour calibration offset
(see two_colour_calibration.py; pass it as --offset, or leave it at zero to report
raw intensity ratios on the heatmap's own axes). A target ratio is snapped to the
nearest available diagonal, so the grid resolves a ratio only to +/- w/2; the
diagonal actually used is reported for every result.

The input is the table the heatmap renders --
``<run>/heatmap_inputs/data/processed_responses.csv`` plus its manifest -- written by
``prepare_heatmap_inputs`` in the main workflow. Nothing here reads raw events, so a
trajectory value can always be traced back to a bin of a rendered panel.

Two estimators are provided, because the published figures do not use the same one:

  paired  (default; METHODS section 5, Figure 2)
          Each bin's value is the geometric mean of the per-replicate paired fold
          changes the pipeline already wrote, i.e. 2 ** mean(log2 fold change) --
          exactly what the heatmap draws. A bin counts only when every biological
          replicate contributed a valid fold change. The trajectory's value is the
          maximum over bins on the diagonal; the replicates at that winning bin are
          returned so the spread can be plotted.

  pooled  (Figure 4)
          Each bin's value is the ratio of the replicate-averaged linear responses,
          reference / sample for suppression. This pools before dividing instead of
          averaging paired ratios, and is reported separately because it can differ
          by tens of percent from `paired` on thin bins.

Averaging replicates WITHIN a bin before maximising is deliberate. Letting each
replicate pick its own best bin and averaging those yields a number belonging to no
single bin, and moves results in both directions (for CasE, 81x versus 87x on one
trajectory and 25.9x versus 20.8x on another).

Bin index 1 is the underflow bin -- everything below the first edge, around 10^3,
plus every negative compensated value. Those cells received essentially no marker,
their background-subtracted response sits at or below zero, and the fold change
explodes. It is dropped on both axes unless --keep-underflow is passed.

Because the trajectory value is a maximum over bins, it grows with the number of
bins sampled: values are comparable only between runs binned the same way. Halving
the bin width in one dataset raised an observed peak from 7.97x to 9.46x. Always
report the grid alongside the value.

Usage:
    python trajectory_sampling.py RUN_DIR --ratio 1:4
    python trajectory_sampling.py RUN_DIR --ratio 32:1 --ratio 1:4 --estimator pooled
    python trajectory_sampling.py RUN_DIR --scan --csv profile.csv
"""

from __future__ import annotations

import argparse
import ast
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

DEFAULT_BIN_DECADES = 0.5

_THREE_MARKER_MESSAGE = """\
This run has {markers} marker axes, so a trajectory is not defined by two of them alone.

A ratio trajectory lives on a plane. With a third marker, every (x, y) position of
that plane holds one bin per level of the third marker, and collapsing them would
average a fold change across doses of a marker you did not choose to vary -- which is
not a ratio measurement and would look entirely plausible in the output. So this is
refused rather than guessed at.

There are two honest ways forward, and they answer different questions.

1. A DESIGNED three-marker co-transfection -- a titration series where you chose the
   y:x and z:x ratios, as in the NOR and NAND gate experiments. Use the release's own
   co-transfection stage instead of this module:

       optional_cotransfection_ratio_scan/   (or notebooks/06_...ipynb)

   It takes x as the reference axis and a ratio design table for y and z, slices the
   cells along a fitted line in three dimensions using the two-colour slopes, and
   scores each design. That is the right tool when the ratios are ones you dialled in.

2. A STOCHASTIC spread where you want the trajectory read off the bin grid, as the
   rendered heatmap panels show it. Hold the third marker at one level and analyse
   that plane, then repeat across levels and read the trend. The axes not used by the
   trajectory are at {extra}; pass {suggestion}.
   `slices_on` lists the levels, and `--describe` names the channels."""
FIRST_EDGE_DECADE = 3.0      # bin 2 starts at 10^3; bin 1 is the underflow catch-all


def ratio_label(log10_ratio: float) -> str:
    """'32:1' or '1:4' from a log10 ratio."""
    return (f"{10 ** log10_ratio:.2g}:1" if log10_ratio >= 0
            else f"1:{10 ** -log10_ratio:.2g}")


def parse_ratio(text: str) -> float:
    """'1:4' -> -0.602. Accepts a bare log10 number too."""
    if ":" in text:
        left, right = text.split(":")
        return float(np.log10(float(left) / float(right)))
    return float(text)


@dataclass
class Bins:
    """One run's heatmap bins, with each bin's diagonal index."""

    frame: pd.DataFrame
    reference: str
    min_events: int
    bin_decades: float
    source: Path

    @property
    def replicates(self) -> int:
        return int(self.frame.biological_replicate.nunique())

    @property
    def diagonals(self) -> np.ndarray:
        return np.sort(self.frame.diagonal.unique())


def load_bins(run_dir, inputs: str = "heatmap_inputs", *,
              bin_decades: float = DEFAULT_BIN_DECADES, min_events: int | None = None,
              x_axis: int = 0, y_axis: int = 1, max_decade: float | None = None,
              slice_axis: int | None = None, slice_bin: int | None = None) -> Bins:
    """Read a run's rendered heatmap table and index every bin by its diagonal.

    `x_axis` and `y_axis` are positions in the saved `bin_2d` / `bin_3d` tuple. The
    ratio scanned is y:x, so set them to match the figure's own orientation. A third
    marker, if present, is left in place: pass the extra positions through
    `slice_axis` on the caller's side if the figure slices on it.

    `max_decade` keeps only bins whose upper edge is at or below 10^max_decade on both
    axes, which is the renderer's own cropping rule.
    """
    run_dir = Path(run_dir)
    inputs_dir = run_dir / inputs
    manifest = json.loads((inputs_dir / "heatmap_input_manifest.json").read_text())
    frame = pd.read_csv(inputs_dir / "data" / "processed_responses.csv").copy()

    column = "bin_2d" if "bin_2d" in frame.columns else "bin_3d"
    index = frame[column].apply(lambda v: ast.literal_eval(v) if isinstance(v, str) else v)
    markers = len(index.iloc[0])
    if markers > 2:
        extra = [i for i in range(markers) if i not in (x_axis, y_axis)]
        if slice_axis is None or slice_bin is None:
            raise SystemExit(_THREE_MARKER_MESSAGE.format(
                markers=markers, extra=extra,
                suggestion=f"slice_axis={extra[0]}, slice_bin=<one bin>"))
        frame = frame[[int(v[slice_axis]) == slice_bin for v in index]]
        index = index[frame.index]
        if frame.empty:
            raise SystemExit(f"no bins with axis {slice_axis} at bin {slice_bin}")
    frame["x_index"] = [int(v[x_axis]) for v in index]
    frame["y_index"] = [int(v[y_axis]) for v in index]
    frame["diagonal"] = bin_decades * (frame.y_index - frame.x_index)

    floor = min_events if min_events is not None else manifest["settings"]["minimum_event_count"]
    frame = frame[frame.event_count >= floor]
    if max_decade is not None:
        limit = int(round((max_decade - FIRST_EDGE_DECADE) / bin_decades)) + 1
        frame = frame[(frame.x_index <= limit) & (frame.y_index <= limit)]
    return Bins(frame.reset_index(drop=True), manifest["reference_condition"],
                int(floor), bin_decades, inputs_dir)


def geometric(values) -> tuple[float, float, float]:
    """Geometric mean, with a standard error taken on the log scale.

    This matches the pipeline, which reports mean_directional_fold_change as
    2 ** mean(log2 fold change), so a bin's value on the rendered heatmap is a
    geometric mean across replicates. The error that comes back is asymmetric in
    linear units, which is what a log-scale standard error looks like.
    """
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v) & (v > 0)]
    if v.size == 0:
        return float("nan"), 0.0, 0.0
    logs = np.log(v)
    mean = float(np.exp(logs.mean()))
    if v.size < 2:
        return mean, 0.0, 0.0
    se = float(logs.std(ddof=1) / np.sqrt(v.size))
    return mean, mean - mean * np.exp(-se), mean * np.exp(se) - mean


def snap(target_log10: float, bin_decades: float = DEFAULT_BIN_DECADES) -> float:
    """The nearest diagonal of a grid of this bin width."""
    return bin_decades * round(target_log10 / bin_decades)


def _on_diagonal(bins: Bins, diagonal: float, keep_underflow: bool) -> pd.DataFrame:
    on = bins.frame[np.isclose(bins.frame.diagonal, diagonal)]
    if not keep_underflow:
        on = on[(on.x_index > 1) & (on.y_index > 1)]
    return on


def peak_on_diagonal(bins: Bins, diagonal: float, *, estimator: str = "paired",
                     keep_underflow: bool = False, min_depth: int = 0,
                     max_cv: float | None = None,
                     direction: str = "reference_over_sample") -> dict:
    """The best bin on one diagonal, aggregated the way the heatmap renders it.

    `min_depth` drops a bin unless its THINNEST member -- across both conditions and
    all replicates -- holds at least that many events, which is stricter than the
    per-row event floor and is the filter the published panels use. It needs the
    `depth` column that `load_rebinned` supplies; with `load_bins` the per-row event
    count stands in for it.

    `max_cv` drops a bin whose three replicates disagree by more than that standard
    deviation of log fold change. Apply it when SEARCHING for an optimum, so a noisy
    thin bin cannot win; leave it off when reading a ratio chosen elsewhere, where
    the spread is a result rather than a disqualification.

    Returns a dict with the winning bin, its value, the per-replicate values and
    event counts at that bin, and how many bins the diagonal offered. Every field is
    NaN/empty when the diagonal has no eligible bin.
    """
    empty = {"diagonal": float(diagonal), "bin": None, "value": float("nan"),
             "per_replicate": [], "events_per_replicate": [], "depth": 0,
             "cv": float("nan"), "bins_on_diagonal": 0, "bins_eligible": 0}
    on = _on_diagonal(bins, diagonal, keep_underflow)
    if on.empty:
        return empty
    experiment = on[on.condition != bins.reference]
    offered = int(experiment.groupby(["x_index", "y_index"]).ngroups)

    if estimator == "paired":
        valid = experiment[experiment.fold_change.notna() & (experiment.fold_change > 0)]
        if valid.empty:
            return {**empty, "bins_on_diagonal": offered}
        grouped = valid.assign(log_fc=np.log(valid.fold_change)).groupby(
            ["x_index", "y_index"])
        per_bin = grouped.log_fc.agg(["mean", "size", "std"])
        per_bin["depth"] = (grouped.depth.min() if "depth" in valid.columns
                            else grouped.event_count.min())
        # the renderer drops a bin unless every biological replicate is present
        per_bin = per_bin[per_bin["size"] >= bins.replicates]
        per_bin = per_bin[per_bin.depth >= min_depth]
        if max_cv is not None:
            per_bin = per_bin[per_bin["std"].fillna(0.0) <= max_cv]
        if per_bin.empty:
            return {**empty, "bins_on_diagonal": offered}
        # log is monotone, so ranking on mean(log) is ranking on the geometric mean
        best = per_bin["mean"].idxmax()
        value = float(np.exp(per_bin["mean"].loc[best]))
        eligible = int(len(per_bin))
        chosen_depth = int(per_bin.depth.loc[best])
        chosen_cv = float(per_bin["std"].loc[best])
    elif estimator == "pooled":
        control = on[on.condition == bins.reference]
        if experiment.empty or control.empty:
            return {**empty, "bins_on_diagonal": offered}
        exp_mean = experiment.groupby(["x_index", "y_index"]).response_linear.mean()
        ctrl_mean = control.groupby(["x_index", "y_index"]).response_linear.mean()
        shared = exp_mean.index.intersection(ctrl_mean.index)
        exp_mean, ctrl_mean = exp_mean.loc[shared], ctrl_mean.loc[shared]
        good = (exp_mean > 0) & (ctrl_mean > 0)
        exp_mean, ctrl_mean = exp_mean[good], ctrl_mean[good]
        if exp_mean.empty:
            return {**empty, "bins_on_diagonal": offered}
        pooled = (ctrl_mean / exp_mean if direction == "reference_over_sample"
                  else exp_mean / ctrl_mean)
        best = pooled.idxmax()
        value = float(pooled.loc[best])
        eligible = int(len(pooled))
        chosen_depth = int(min(experiment.event_count.min(), control.event_count.min()))
        chosen_cv = float("nan")
    else:
        raise ValueError(f"estimator must be 'paired' or 'pooled', got {estimator!r}")

    at_best = experiment[(experiment.x_index == best[0]) & (experiment.y_index == best[1])]
    at_best = at_best.sort_values("biological_replicate")
    return {"diagonal": float(diagonal), "bin": (int(best[0]), int(best[1])),
            "value": value,
            "per_replicate": [float(v) for v in at_best.fold_change],
            "events_per_replicate": [int(c) for c in at_best.event_count],
            "depth": chosen_depth, "cv": chosen_cv,
            "bins_on_diagonal": offered, "bins_eligible": eligible}


def sample_trajectory(bins: Bins, target_log10: float, *, offset: float = 0.0,
                      estimator: str = "paired", keep_underflow: bool = False,
                      min_depth: int = 0, max_cv: float | None = None,
                      direction: str = "reference_over_sample") -> dict:
    """One trajectory: snap the target ratio to a diagonal and take its best bin.

    `offset` is the two-colour calibration offset c. Pass it to express a molar
    ratio on this run's own intensity grid; leave it at zero to work in raw
    intensity ratios, which is what the rendered heatmap axes show.
    """
    diagonal = snap(target_log10 + offset, bins.bin_decades)
    result = peak_on_diagonal(bins, diagonal, estimator=estimator,
                              keep_underflow=keep_underflow, min_depth=min_depth,
                              max_cv=max_cv, direction=direction)
    mean, low, high = geometric(result["per_replicate"])
    result.update({
        "target_log10": float(target_log10),
        "target_label": ratio_label(target_log10),
        "offset_log10": float(offset),
        "diagonal_log10_calibrated": float(diagonal - offset),
        "diagonal_label": ratio_label(diagonal - offset),
        "replicate_geometric_mean": mean,
        "error_low": low, "error_high": high,
        "estimator": estimator,
    })
    return result


def scan_diagonals(bins: Bins, *, offset: float = 0.0, estimator: str = "paired",
                   keep_underflow: bool = False, min_depth: int = 0,
                   max_cv: float | None = None,
                   direction: str = "reference_over_sample") -> pd.DataFrame:
    """Every diagonal the grid offers, as a ratio-response profile."""
    rows = []
    for diagonal in bins.diagonals:
        result = peak_on_diagonal(bins, diagonal, estimator=estimator,
                                  keep_underflow=keep_underflow, min_depth=min_depth,
                                  max_cv=max_cv, direction=direction)
        if result["bin"] is None:
            continue
        mean, low, high = geometric(result["per_replicate"])
        rows.append({
            "diagonal_log10_raw": result["diagonal"],
            "ratio_label": ratio_label(result["diagonal"] - offset),
            "ratio_log10_calibrated": result["diagonal"] - offset,
            "value": result["value"],
            "replicate_geometric_mean": mean,
            "error_low": low, "error_high": high,
            "bin_x": result["bin"][0], "bin_y": result["bin"][1],
            "depth": result["depth"], "cv": result["cv"],
            "per_replicate": result["per_replicate"],
            "events_per_replicate": result["events_per_replicate"],
            "bins_on_diagonal": result["bins_on_diagonal"],
            "bins_eligible": result["bins_eligible"],
        })
    return pd.DataFrame(rows)


def find_optimum(bins: Bins, *, estimator: str = "paired", min_depth: int = 0,
                 max_cv: float | None = 0.15, keep_underflow: bool = False,
                 direction: str = "reference_over_sample") -> dict:
    """The system's own best trajectory: the diagonal whose best bin is largest.

    The CV guard defaults ON here and OFF in `peak_on_diagonal`, which is the
    asymmetry that matters: a thin bin with wildly disagreeing replicates must not
    be allowed to WIN a search, but once a ratio has been chosen -- by this search,
    by another system, or by hand -- every system is read at it on equal terms and
    the spread is reported rather than used to exclude.

    Returns the same dict `peak_on_diagonal` returns, or None when nothing qualifies.
    """
    best = None
    for diagonal in bins.diagonals:
        found = peak_on_diagonal(bins, diagonal, estimator=estimator,
                                 keep_underflow=keep_underflow, min_depth=min_depth,
                                 max_cv=max_cv, direction=direction)
        if found["bin"] is None or not np.isfinite(found["value"]):
            continue
        if best is None or found["value"] > best["value"]:
            best = found
    if best is not None:
        best["label"] = ratio_label(best["diagonal"])
    return best


def describe(run_dir) -> None:
    """Everything you need to write a config for this run, read from its metadata.

    Loads no events. Run this first on a run you have not analysed before: it names
    the channels, the contrast groups and their replicate counts, the control
    samples, and which of the two input backends the run can feed.
    """
    run_dir = Path(run_dir)
    print(f"{run_dir}\n")

    plan = run_dir / "metadata" / "experiment.yaml"
    if plan.exists():
        import yaml
        panel = yaml.safe_load(plan.read_text()).get("panel", {})
        inputs = panel.get("input_channels", [])
        print("panel")
        print(f"  input channels     {inputs}")
        print(f"  response channel   {panel.get('response_channel')}")
        if len(inputs) >= 2:
            print(f"  the saved bin tuple is in input-channel order, so x_axis 0 is "
                  f"{inputs[0]} and y_axis 1 is {inputs[1]};")
            print(f"  a ratio of {inputs[1]} : {inputs[0]} needs "
                  f'numerator "{inputs[1]}", denominator "{inputs[0]}"')
        if len(inputs) > 2:
            print(f"\n  THREE MARKERS. A trajectory uses two of them; the third is a "
                  f"dose level\n  to be held, not averaged over. Pick the two for the "
                  f"ratio, then pass the\n  remaining one as --slice-channel with a "
                  f"--slice-bin. --list-slices shows the\n  levels. Analysing without "
                  f"a slice is refused, because collapsing the third\n  marker silently "
                  f"averages a fold change across doses you did not vary.")
    else:
        print(f"no {plan.relative_to(run_dir)} - run the metadata finalization step")

    comparisons = run_dir / "metadata" / "comparisons.csv"
    if comparisons.exists():
        table = pd.read_csv(comparisons)
        print("\ncontrast groups  (use one as `contrast_group` in the config)")
        for name, rows in table.groupby("contrast_group"):
            reps = sorted(int(r) for r in rows.biological_replicate.unique())
            print(f"  {name:<28s} {len(reps)} biological replicate(s) {reps}")
            if len(reps) < 3:
                print("      note: fewer than 3 replicates. Trajectories still compute, "
                      "but the t intervals in ratio_profile.py need 3.")
    else:
        print("\nno metadata/comparisons.csv - nothing can be paired")

    samples = run_dir / "metadata" / "samples.csv"
    if samples.exists():
        ids = pd.read_csv(samples).sample_id
        controls = [s.split("__", 1)[-1] for s in ids if "__controls" in s]
        print(f"\ncontrol samples  {controls or 'none found'}")
        if "controls_ntf" not in controls:
            print("  no controls_ntf: ratio_profile.py cannot set its positivity cuts.")
        two_colour = [c for c in controls if c != "controls_ntf"]
        if two_colour:
            print(f"  for calibration, pass the 1:1 two-colour tube as --control, "
                  f"one of {two_colour}")

    print("\ninput backends available for this run")
    prepared = sorted(d.name for d in run_dir.glob("heatmap_inputs*") if d.is_dir())
    print(f'  source "heatmap_inputs"   {prepared or "none - run prepare_heatmap_inputs first"}')
    events = run_dir / "notebook_analysis" / "events" / "preprocessed"
    count = len(list(events.glob("*.parquet"))) if events.is_dir() else 0
    print(f'  source "rebin"            {count} preprocessed event files'
          if count else '  source "rebin"            no preprocessed events - run Notebook 02')

    gating = run_dir / "notebook_analysis" / "gating" / "logicle_parameters.json"
    clean = run_dir / "notebook_analysis" / "clean_data"
    print("\nalso needed")
    print(f"  logicle parameters  {'yes' if gating.exists() else 'MISSING'}")
    print(f"  clean_data workbooks  "
          f"{len(list(clean.glob('*_clean_data.xlsx'))) if clean.is_dir() else 0} "
          f"(two_colour_calibration.py reads one of these)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("run_dir", help="a finished analysis directory")
    parser.add_argument("--source", default="heatmap_inputs",
                        choices=("heatmap_inputs", "rebin"),
                        help="read the prepared heatmap table, or bin the run's saved "
                             "events on the spot. Use rebin when the run was never "
                             "exported for heatmaps; --describe says which are available")
    parser.add_argument("--inputs", default="heatmap_inputs",
                        help="name of the prepared heatmap-inputs folder, for "
                             "--source heatmap_inputs")
    parser.add_argument("--contrast-group", default=None,
                        help="which contrast to pair, for --source rebin; "
                             "--describe lists them")
    parser.add_argument("--edge-count", type=int, default=17,
                        help="bin edges, for --source rebin: 17 = 0.25 decade, 9 = 0.5")
    parser.add_argument("--slice-channel", default=None,
                        help="third marker, held at one level rather than averaged over")
    parser.add_argument("--slice-bin", type=int, default=None,
                        help="which level of --slice-channel; --list-slices shows them")
    parser.add_argument("--slice-edge-count", type=int, default=None,
                        help="bin the slicing axis more coarsely than the plotted axes")
    parser.add_argument("--list-slices", action="store_true",
                        help="list the levels of --slice-channel and exit")
    parser.add_argument("--min-depth", type=int, default=0,
                        help="a bin needs this many events in its THINNEST member")
    parser.add_argument("--ratio", action="append", default=[], metavar="A:B",
                        help="a trajectory to sample, e.g. 1:4 or 32:1; repeatable")
    parser.add_argument("--scan", action="store_true",
                        help="report every diagonal instead of named ratios")
    parser.add_argument("--describe", action="store_true",
                        help="print this run's channels, contrast groups, controls and "
                             "available input backends, then exit. Start here on a run "
                             "you have not analysed before.")
    parser.add_argument("--estimator", default="paired", choices=("paired", "pooled"))
    parser.add_argument("--direction", default="reference_over_sample",
                        choices=("reference_over_sample", "sample_over_reference"),
                        help="suppression or activation; used by --estimator pooled")
    parser.add_argument("--offset", type=float, default=0.0,
                        help="two-colour calibration offset c, in decades "
                             "(see two_colour_calibration.py); default 0 = raw ratios")
    parser.add_argument("--bin-decades", type=float, default=DEFAULT_BIN_DECADES)
    parser.add_argument("--min-events", type=int, default=None,
                        help="override the manifest's minimum_event_count")
    parser.add_argument("--max-decade", type=float, default=None,
                        help="keep only bins whose upper edge is <= 10^this on both axes")
    parser.add_argument("--x-axis", type=int, default=0,
                        help="position of the x marker in the saved bin tuple")
    parser.add_argument("--y-axis", type=int, default=1,
                        help="position of the y marker; the ratio scanned is y:x")
    parser.add_argument("--x-channel", default=None,
                        help="x marker by name, for --source rebin; "
                             "defaults to the run's first input channel")
    parser.add_argument("--y-channel", default=None,
                        help="y marker by name, for --source rebin; the ratio is y:x")
    parser.add_argument("--slice-axis", type=int, default=None,
                        help="position of the third marker in the saved bin tuple, "
                             "for --source heatmap_inputs")
    parser.add_argument("--keep-underflow", action="store_true",
                        help="keep bin index 1, the below-10^3 catch-all; not advised")
    parser.add_argument("--csv", help="write the result table here")
    args = parser.parse_args()

    if args.describe:
        describe(args.run_dir)
        return
    if args.list_slices:
        if not (args.slice_channel and args.contrast_group):
            parser.error("--list-slices needs --slice-channel and --contrast-group")
        print(slices_on(args.run_dir, args.contrast_group, args.slice_channel,
                        edge_count=args.slice_edge_count or args.edge_count
                        ).to_string(index=False))
        return
    if not args.scan and not args.ratio:
        parser.error("give at least one --ratio, or --scan, or --describe")

    if args.source == "rebin":
        if not args.contrast_group:
            parser.error("--source rebin needs --contrast-group; "
                         "run with --describe to list them")
        bins = load_rebinned(args.run_dir, args.contrast_group,
                             edge_count=args.edge_count,
                             x_channel=args.x_channel, y_channel=args.y_channel,
                             max_decade=args.max_decade,
                             min_events=args.min_events or 0,
                             slice_channel=args.slice_channel,
                             slice_bin=args.slice_bin,
                             slice_edge_count=args.slice_edge_count,
                             direction=args.direction)
    else:
        bins = load_bins(args.run_dir, args.inputs, bin_decades=args.bin_decades,
                         min_events=args.min_events, x_axis=args.x_axis,
                         y_axis=args.y_axis, max_decade=args.max_decade,
                         slice_axis=args.slice_axis, slice_bin=args.slice_bin)
    print(f"{bins.source}: {len(bins.frame)} rows, {bins.replicates} biological "
          f"replicates, reference '{bins.reference}', >= {bins.min_events} events, "
          f"{bins.bin_decades:g} decade bins")

    if args.scan:
        table = scan_diagonals(bins, offset=args.offset, estimator=args.estimator,
                               keep_underflow=args.keep_underflow,
                               min_depth=args.min_depth, direction=args.direction)
        shown = table[["ratio_label", "replicate_geometric_mean", "bin_x", "bin_y",
                       "bins_eligible", "events_per_replicate"]]
        print(shown.to_string(index=False))
    else:
        rows = [sample_trajectory(bins, parse_ratio(r), offset=args.offset,
                                  estimator=args.estimator,
                                  keep_underflow=args.keep_underflow,
                                  min_depth=args.min_depth,
                                  direction=args.direction) for r in args.ratio]
        table = pd.DataFrame(rows)
        print(table[["target_label", "diagonal_label", "replicate_geometric_mean",
                     "bin", "per_replicate", "events_per_replicate"]].to_string(index=False))

    if args.csv:
        table.to_csv(args.csv, index=False)
        print(f"\nwrote {args.csv}")



# ---------------------------------------------------------------------------------
# Second input backend: bin a finished run directly, at any bin width.
#
# `load_bins` needs a prepared heatmap_inputs folder, which only exists once
# `prepare_heatmap_inputs` has been run and which fixes the grid at whatever width
# that run was configured for. `load_rebinned` instead reads the run's saved
# per-event parquet through rebin_finished_run and bins it on the spot, so a
# trajectory can be sampled at a width the run was never rendered at, and on runs
# that were never exported for heatmaps at all.
#
# It reproduces the pipeline estimator exactly, including the non-obvious behaviour
# that events with a NEGATIVE compensated value are folded into bin 1 rather than
# dropped. Bin 1 is still excluded from trajectories, for the reason above.
# ---------------------------------------------------------------------------------

def load_rebinned(run_dir, contrast_group: str, *, edge_count: int = 17,
                  x_channel: str | None = None, y_channel: str | None = None,
                  max_decade: float | None = None, min_events: int = 0,
                  slice_channel: str | None = None, slice_bin: int | None = None,
                  slice_edge_count: int | None = None,
                  direction: str = "reference_over_sample") -> Bins:
    """Bin a finished run at `edge_count` edges and pair it into the same Bins shape.

    `edge_count` E gives a bin width of 4/(E-1) decades over 10^3 to 10^7: 17 edges
    is 0.25 decade, 9 edges is 0.5. The ratio scanned is y_channel : x_channel; both
    default to the run's own input-channel order.

    Every row carries a `depth` column, the smallest sample count in that bin across
    the experiment and control members of its replicate pair. `min_depth` in
    `peak_on_diagonal` filters on it, which is the floor the published panels use --
    a bin is only as trustworthy as its thinnest member, and a fold change built on
    a bin with 400 control events and 6 experiment events is not a measurement.
    """
    import rebin_finished_run as rb

    run_dir = Path(run_dir)
    probe = rb.sample_grids(run_dir, edge_count)[2]
    x_channel = x_channel or probe[0]
    y_channel = y_channel or probe[1]
    others = [c for c in probe if c not in (x_channel, y_channel)]
    if others and slice_channel is None:
        raise SystemExit(_THREE_MARKER_MESSAGE.format(
            markers=len(probe), extra=others,
            suggestion=f'slice_channel="{others[0]}", slice_bin=<one bin>'))
    if slice_channel is not None and slice_bin is None:
        raise SystemExit(f"slice_channel={slice_channel!r} needs slice_bin; "
                         f"slices_on() lists the levels available")

    # The slicing axis is usually binned more coarsely than the two plotted axes:
    # it is a dose level being held, not a ratio being resolved.
    edges = edge_count
    if slice_channel is not None and slice_edge_count:
        edges = {c: edge_count for c in probe}
        edges[slice_channel] = slice_edge_count
    grids, comparisons, inputs, _, _ = rb.sample_grids(run_dir, edges)
    pairs = comparisons[comparisons.contrast_group == contrast_group]
    if pairs.empty:
        raise SystemExit(f"{run_dir.name}: no comparisons with contrast_group "
                         f"'{contrast_group}'; have "
                         f"{sorted(comparisons.contrast_group.unique())}")

    xi, yi = inputs.index(x_channel), inputs.index(y_channel)
    si = inputs.index(slice_channel) if slice_channel is not None else None
    width = 4.0 / (edge_count - 1)
    top = (None if max_decade is None
           else 1 + int(round((max_decade - FIRST_EDGE_DECADE) / width)))

    rows = []
    for pair in pairs.itertuples():
        experiment, control = grids[pair.experiment_sample_id], grids[pair.control_sample_id]
        for key in experiment.index.intersection(control.index):
            if si is not None and int(key[si]) != slice_bin:
                continue
            e, c = experiment.loc[key], control.loc[key]
            x, y = int(key[xi]), int(key[yi])
            if top is not None and (x > top or y > top):
                continue
            depth = int(min(e["size"], c["size"]))
            if depth < min_events:
                continue
            fold = float("nan")
            if e["resp"] > 0 and c["resp"] > 0:
                fold = (c["resp"] / e["resp"] if direction == "reference_over_sample"
                        else e["resp"] / c["resp"])
            for condition, member in (("EXP", e), ("CTRL", c)):
                rows.append({
                    "condition": condition,
                    "biological_replicate": int(pair.biological_replicate),
                    "response_linear": float(member["resp"]),
                    "event_count": int(member["size"]),
                    "depth": depth,
                    "fold_change": fold,
                    "x_index": x, "y_index": y,
                    "diagonal": width * (y - x)})
    if not rows:
        raise SystemExit(f"{run_dir.name}/{contrast_group}: no paired bins survived")
    tag = f"[rebinned E={edge_count}"
    tag += f", {slice_channel} bin {slice_bin}]" if slice_channel else "]"
    return Bins(pd.DataFrame(rows), "CTRL", int(min_events), width, run_dir / tag)


def slices_on(run_dir, contrast_group: str, slice_channel: str, *,
              edge_count: int = 9) -> pd.DataFrame:
    """The levels of a third marker, with how many events each holds.

    Use it to pick `slice_bin`. Bin 1 is the underflow catch-all; a level with few
    events will not support a trajectory, however many bins it nominally has.
    """
    import rebin_finished_run as rb

    width = 4.0 / (edge_count - 1)
    grids, comparisons, inputs, _, _ = rb.sample_grids(Path(run_dir), edge_count)
    pairs = comparisons[comparisons.contrast_group == contrast_group]
    si = inputs.index(slice_channel)
    rows = []
    for sample in [*pairs.experiment_sample_id, *pairs.control_sample_id]:
        grid = grids[sample]
        for key, value in zip(grid.index, grid["size"]):
            rows.append({"slice_bin": int(key[si]), "events": int(value)})
    table = (pd.DataFrame(rows).groupby("slice_bin")
             .agg(events=("events", "sum"), cells=("events", "size")).reset_index())
    table["spans"] = [
        "below 10^3" if b == 1 else
        f"10^{FIRST_EDGE_DECADE + (b - 2) * width:g}-10^{FIRST_EDGE_DECADE + (b - 1) * width:g}"
        for b in table.slice_bin]
    return table

if __name__ == "__main__":
    main()
