"""Trajectory panel, two-marker suppression system on logicle axes (the Figure 2 layout).

A  ILLUSTRATION ONLY. Single cells from one poly-transfection, scattered by how much
   of each marker they received, on the same logicle axes the gating used. A fixed
   marker ratio is a band of cells -- that band is a trajectory, and the cells in it
   are the ones a trajectory samples. The band is a straight diagonal only in the
   log-like upper decades; it bends and flattens near zero, where logicle turns
   linear so it can show zero and negative events. Pass --log-axes for plain log
   axes, on which the band is straight everywhere but non-positive events are
   dropped. Nothing in A is quantitatively tied to B: it carries no fold change,
   marks no winning bin, and the bands are drawn only to show where the ratios
   scored in B fall.
B  The measurement: every system sampled along every trajectory, read off the
   heatmap bins with the `paired` estimator (geometric mean of the per-replicate
   fold changes at the diagonal's best bin). The x-group label is coloured to match
   its band in A.

Each system's optimal ratio comes from the summary.json that ratio_profile.py
writes, so run that first. A system may instead be pinned to a stated ratio with
`pinned_ratio` in the config or --ratio on the command line, which is the honest
thing to do when the fitted optimum moves with an analysis choice; pinned systems
are named under panel B.

Ratios are reported RAW by default, on the heatmap's own intensity axes, so a
trajectory can be traced directly on the rendered heatmap panel. --calibrate maps
each system's molar optimum onto its own instrumental grid instead.

Usage:
    python figure2_trajectory_panel.py --config my_config.json \
        --summary ratio_profile_output/summary.json --output figure2_panel
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from cytoflow.utility.logicle_ext.Logicle import Logicle  # noqa: E402

from ratio_profile import load_config  # noqa: E402
from trajectory_sampling import (  # noqa: E402
    find_optimum, geometric, load_bins, load_rebinned, parse_ratio,
    peak_on_diagonal, ratio_label, snap,
)

# A channel with a wide linearisation region packs zero and 10^3 within a couple of
# percent of the axis, so a decade label is blanked when it would sit on its
# neighbour. The tick mark stays; only the text goes.
MIN_TICK_GAP = 0.025

# Colour carries exactly ONE thing in each panel: the ratio group in A, the system
# in B. Bar colours therefore never set the band colours -- a system drawn as a
# white bar would otherwise draw an invisible band. One hue per distinct trajectory,
# in the order the trajectories are found.
RATIO_COLOURS = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a"]

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8})


class Scale:
    """The exact logicle the gating used for one channel, plus its valid data range."""

    def __init__(self, parameters: Path, channel: str) -> None:
        spec = next(p for p in json.loads(parameters.read_text())
                    if p["channel"] == channel)
        self._logicle = Logicle(spec["T"], spec["W"], spec["M"], spec["A"])
        # a hair inside the bounds: the transform rejects its own endpoints
        self._lo = spec["lower_bound"] * (1 - 1e-9) + 1e-6
        self._hi = spec["upper_bound"] * (1 - 1e-9)

    def display(self, values) -> np.ndarray:
        clipped = np.clip(np.atleast_1d(np.asarray(values, float)), self._lo, self._hi)
        return np.array([self._logicle.scale(float(v)) for v in clipped])

    def data(self, display) -> np.ndarray:
        return np.array([self._logicle.inverse(float(d))
                         for d in np.atleast_1d(np.asarray(display, float))])

    def ticks(self, decades):
        """Major ticks at zero and each decade, minor ticks at the usual subdivisions."""
        major = [0.0] + [10.0 ** d for d in decades]
        labels = ["0"] + [f"$10^{{{d}}}$" for d in decades]
        placed = self.display(major)
        kept = placed[0]
        for i in range(1, len(labels)):
            if placed[i] - kept < MIN_TICK_GAP:
                labels[i] = ""
            else:
                kept = placed[i]
        minor = [m * 10.0 ** d for d in (2, *decades[:-1]) for m in range(2, 10)]
        minor += [10.0 ** 2, -(10.0 ** 2), -(5 * 10.0 ** 2), -(10.0 ** 3)]
        return self.display(major), labels, self.display(minor)


def band_edges(ratio: float, band: float, xs: np.ndarray):
    """Lower and upper y values of a trajectory band, valid for negative x too."""
    return (np.minimum(xs * ratio / band, xs * ratio * band),
            np.maximum(xs * ratio / band, xs * ratio * band))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--config", required=True)
    parser.add_argument("--summary", default=None,
                        help="summary.json from ratio_profile.py, for optima fitted "
                             "on single cells. Omit it to let each system pick its "
                             "own best diagonal off the bins instead, which is what "
                             "the published panel does.")
    parser.add_argument("--output", default="figure2_trajectory_panel")
    parser.add_argument("--calibrate", action="store_true",
                        help="map each molar optimum onto its own instrumental grid; "
                             "off by default so ratios match the heatmap axes")
    parser.add_argument("--min-events", type=int, default=None)
    parser.add_argument("--ratio", action="append", default=[], metavar="SYSTEM=RATIO",
                        help="pin a trajectory, e.g. --ratio \"CasE DNA=1:4\"; repeatable")
    parser.add_argument("--log-axes", action="store_true",
                        help="draw panel A on plain log axes instead of logicle")
    parser.add_argument("--max-decade", type=float, default=None,
                        help="cap the bins panel B draws from, 10^this on either axis; "
                             "overrides each system's own window. Panel A is an "
                             "illustration and is unaffected")
    parser.add_argument("--yscale", default=None, choices=("linear", "log"),
                        help="bar axis; log when the systems span two orders")
    parser.add_argument("--min-depth", type=int, default=None,
                        help="a bin needs this many events in its THINNEST member")
    parser.add_argument("--max-cv", type=float, default=None,
                        help="spread guard used only when searching for an optimum")
    args = parser.parse_args()

    config = load_config(args.config)
    panel = config.get("panel", {})
    summary = (json.loads(Path(args.summary).read_text()) if args.summary else None)
    source = config.get("source", "heatmap_inputs")
    min_depth = args.min_depth if args.min_depth is not None else config.get("min_depth", 0)
    max_cv = args.max_cv if args.max_cv is not None else config.get("max_cv", 0.15)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)

    systems = config["systems"]
    colours = {s["name"]: s.get("colour", "#777777") for s in systems}
    ratio_palette = panel.get("ratio_colours", RATIO_COLOURS)
    bin_decades = config.get("bin_decades", 0.5)

    overrides = {s["name"]: s["pinned_ratio"] for s in systems if s.get("pinned_ratio")}
    for item in args.ratio:
        key, _, value = item.partition("=")
        overrides[key.strip()] = value.strip()

    offsets, bins = {}, {}
    for system in systems:
        name, root = system["name"], Path(system["root"])
        offsets[name] = ((summary["systems"][name]["calibration_offset_log10"]
                          if summary else 0.0) if args.calibrate else 0.0)
        window = (args.max_decade if args.max_decade is not None
                  else system.get("max_decade"))
        if source == "rebin":
            # Bin the run on the spot. Needed for any run that was never exported
            # for heatmaps, and for a bin width the run was not rendered at.
            bins[name] = load_rebinned(
                root, system["contrast_group"],
                edge_count=config.get("edge_count", 17),
                x_channel=config["denominator"], y_channel=config["numerator"],
                max_decade=window, min_events=args.min_events or 0,
                direction=config.get("direction", "reference_over_sample"))
        else:
            bins[name] = load_bins(root, system.get("inputs", "heatmap_inputs"),
                                   bin_decades=bin_decades, min_events=args.min_events,
                                   x_axis=config.get("x_axis", 0),
                                   y_axis=config.get("y_axis", 1),
                                   max_decade=window)
    bin_decades = next(iter(bins.values())).bin_decades

    # Where each trajectory comes from, in order of precedence: a pin, a fitted
    # single-cell optimum from ratio_profile.py, or the system's own best diagonal.
    optima = {}
    for system in systems:
        name = system["name"]
        if name in overrides:
            optima[name] = parse_ratio(overrides[name])
        elif summary is not None:
            optima[name] = summary["systems"][name]["optimum_log10_mean_ci"][0]
        elif system.get("defines_ratio", True):
            best = find_optimum(bins[name], min_depth=min_depth, max_cv=max_cv,
                                direction=config.get("direction",
                                                     "reference_over_sample"))
            if best is None:
                raise SystemExit(f"{name}: no diagonal qualifies as an optimum")
            optima[name] = best["diagonal"] - offsets[name]
            print(f"{name:26s} optimum {best['label']:>8s}  {best['value']:6.2f}x  "
                  f"depth {best['depth']:5d}  cv {best['cv']:.3f}")

    # A flat system has no optimum -- asking an unresponsive surface for its best
    # ratio is meaningless -- so `defines_ratio: false` systems are read at the
    # ratios the working ones define, which is where their flatness is the message.
    # Two systems can also land on the SAME diagonal, and a duplicated group would
    # just be a second copy of the same bars, so distinct diagonals are kept once.
    groups, seen = [], []
    for system in systems:
        name = system["name"]
        if name not in optima:
            continue
        if any(abs(optima[name] - optima[g]) < 1e-9 for g in seen):
            continue
        seen.append(name)
        groups.append(name)
    band_colour = {name: ratio_palette[i % len(ratio_palette)]
                   for i, name in enumerate(groups)}

    fig = plt.figure(figsize=tuple(panel.get("figsize", (10.6, 4.1))), layout="constrained")
    axes = fig.subplot_mosaic([["A", "B", "B"]])
    ax_map, ax_bar = axes["A"], axes["B"]

    # ---- A: illustration only, real cells but no numbers carried into B -------------
    scatter_system = next(s for s in systems
                          if s["name"] == panel.get("scatter_system", groups[0]))
    scatter_root = Path(scatter_system["root"])
    events = pd.read_parquet(scatter_root / panel["scatter_file"])
    rng = np.random.default_rng(0)
    points = min(int(panel.get("scatter_points", 25000)), len(events))
    sample = events.iloc[rng.choice(len(events), size=points, replace=False)]
    x = sample[f"{config['denominator']}_comp"].to_numpy()   # x is the denominator
    y = sample[f"{config['numerator']}_comp"].to_numpy()     # y is the numerator
    band = 10 ** (bin_decades / 2)       # a trajectory is a band, not a hairline
    x_label = panel.get("x_label", config["denominator"])
    y_label = panel.get("y_label", config["numerator"])

    if args.log_axes:
        keep = (x > 0) & (y > 0)
        ax_map.scatter(x[keep], y[keep], s=2, c="#9a9a9a", alpha=0.28, lw=0,
                       rasterized=True)
        lo, hi = panel.get("log_axis_range", [10 ** 2.6, 10 ** 6.0])
        edge = np.array([lo, hi])
        for owner in groups:
            ratio = 10 ** optima[owner]
            ax_map.fill_between(edge, edge * ratio / band, edge * ratio * band,
                                color=band_colour[owner], alpha=0.16, lw=0)
            ax_map.plot(edge, edge * ratio, color=band_colour[owner], lw=2.0,
                        label=f"{ratio_label(optima[owner])}  ({owner})")
        ax_map.set_xscale("log")
        ax_map.set_yscale("log")
        ax_map.set_xlim(lo, hi)
        ax_map.set_ylim(lo, hi)
        ax_map.set_xlabel(f"{x_label} (log)", fontsize=7.5)
        ax_map.set_ylabel(f"{y_label} (log)", fontsize=7.5)
        subtitle = "plain log axes; cells below zero are dropped"
    else:
        parameters = scatter_root / "notebook_analysis" / "gating" / "logicle_parameters.json"
        sx, sy = Scale(parameters, config["denominator"]), Scale(parameters, config["numerator"])
        floor, top = panel.get("axis_floor", -1.5e3), panel.get("axis_top", 1.0e6)
        decades = tuple(panel.get("tick_decades", (3, 4, 5, 6)))
        # Every event is drawn, negatives included -- that is the point of logicle.
        ax_map.scatter(sx.display(x), sy.display(y), s=2, c="#b0b0b0", alpha=0.30,
                       lw=0, rasterized=True, zorder=1)
        view = sx.display([floor, top])
        grid = np.linspace(view[0], view[1], 500)
        grid_x = sx.data(grid)                  # walk the x axis in display units
        for owner in groups:
            ratio = 10 ** optima[owner]
            low, high = band_edges(ratio, band, grid_x)
            ax_map.fill_between(grid, sy.display(low), sy.display(high),
                                color=band_colour[owner], alpha=0.13, lw=0, zorder=2)
        for owner in groups:
            ratio = 10 ** optima[owner]
            low, high = band_edges(ratio, band, x)
            inside = (y >= low) & (y <= high)   # the cells this trajectory samples
            ax_map.scatter(sx.display(x[inside]), sy.display(y[inside]), s=2.6,
                           c=band_colour[owner], alpha=0.55, lw=0, rasterized=True,
                           zorder=3)
            ax_map.plot(grid, sy.display(grid_x * ratio), color=band_colour[owner],
                        lw=2.0, zorder=4,
                        label=f"{ratio_label(optima[owner])}  ({owner})")
        for scale, set_ticks, set_lim in ((sx, ax_map.set_xticks, ax_map.set_xlim),
                                          (sy, ax_map.set_yticks, ax_map.set_ylim)):
            major, labels, minor = scale.ticks(decades)
            set_ticks(major, labels)
            set_ticks(minor, minor=True)
            set_lim(*scale.display([floor, top]))
        ax_map.tick_params(which="minor", length=2, width=0.5)
        ax_map.tick_params(which="major", labelsize=6.8)
        ax_map.set_xlabel(f"{x_label} (logicle)", fontsize=7.5)
        ax_map.set_ylabel(f"{y_label} (logicle)", fontsize=7.5)
        subtitle = "logicle axes; the band bends near zero"

    ax_map.set_title(f"A  A ratio is a band of cells\n({subtitle})", loc="left",
                     fontsize=8.5)
    legend = ax_map.legend(fontsize=6.4, loc="upper left", labelcolor="linecolor",
                           handlelength=1.4, framealpha=0.92, borderpad=0.5)
    legend.get_frame().set(facecolor="white", edgecolor="#cccccc", linewidth=0.6)
    for side in ("top", "right"):
        ax_map.spines[side].set_visible(False)

    # ---- B: the bars those trajectories become --------------------------------------
    # the group's bars share a fixed span, so five systems give thinner bars rather
    # than a wider group that collides with its neighbour
    width = panel.get("bar_span", 0.78) / len(systems)
    records = []
    for offset_index, system in enumerate(systems):
        name, colour = system["name"], colours[system["name"]]
        xs, heights, errs, reps = [], [], [], []
        for group_index, owner in enumerate(groups):
            diagonal = snap(optima[owner] + offsets[name], bin_decades)
            found = peak_on_diagonal(bins[name], diagonal, min_depth=min_depth,
                                     max_cv=None,
                                     direction=config.get("direction",
                                                          "reference_over_sample"))
            values = np.asarray(found["per_replicate"], float)
            xs.append(group_index + (offset_index - (len(systems) - 1) / 2) * width)
            height, low_err, high_err = geometric(values)
            heights.append(height)
            errs.append((low_err, high_err))
            reps.append(values)
            records.append({
                "trajectory_of": owner, "ratio": ratio_label(optima[owner]),
                "system": name,
                "diagonal_used_log10": diagonal - offsets[name],
                "diagonal_label": ratio_label(diagonal - offsets[name]),
                "winning_bin": found["bin"],
                "peak_fold_change_mean": height,
                "peak_fold_change_per_replicate": values.tolist(),
                "events_in_peak_bin_per_replicate": found["events_per_replicate"],
                "own_optimum": owner == name})
        own = [owner == name for owner in groups]
        ax_bar.bar(xs, heights, width, yerr=np.array(errs).T, capsize=3, color=colour,
                   label=name, edgecolor="black",
                   linewidth=[1.4 if o else 0.5 for o in own], zorder=2,
                   error_kw={"lw": 1.0, "zorder": 4})
        for px, values, height, err in zip(xs, reps, heights, errs):
            ax_bar.scatter([px] * len(values), values, facecolors="white",
                           edgecolors="#444444", s=12, lw=0.6, zorder=5)
            # sit the value above whatever is tallest here: the cap or the replicates
            crown = max([height + err[1], *values]) if len(values) else height
            ax_bar.annotate(f"{height:.0f}x", (px, crown), fontsize=6.5, ha="center",
                            va="bottom", xytext=(0, 4), textcoords="offset points",
                            zorder=6)

    values_drawn = [r["peak_fold_change_mean"] for r in records]
    yscale = args.yscale or panel.get("yscale", "linear")
    if yscale == "log":
        # the systems here span two orders; on a linear axis the flat ones vanish
        ax_bar.set_yscale("log")
        ticks = [t for t in (1, 2, 5, 10, 20, 50, 100, 200)
                 if t <= float(np.nanmax(values_drawn)) * 2]
        ax_bar.set_yticks(ticks, [f"{t}x" for t in ticks])
        ax_bar.set_ylim(1, float(np.nanmax(values_drawn)) * 1.8)
    else:
        top_value = float(np.nanmax(values_drawn)) * 1.35
        ticks = [t for t in (0, 20, 40, 60, 80, 100, 150, 200) if t <= top_value]
        ax_bar.set_yticks(ticks, [f"{t}x" for t in ticks])
        ax_bar.set_ylim(0, top_value)
    ax_bar.axhline(1, color="#bbbbbb", lw=0.8, ls=":")
    ax_bar.set_xticks(range(len(groups)), [ratio_label(optima[g]) for g in groups])
    for tick, owner in zip(ax_bar.get_xticklabels(), groups):
        tick.set_color(band_colour[owner])  # ties each x group to its band in A
        tick.set_fontweight("bold")
    note = (" ; " + ", ".join(f"{k} pinned to {v}" for k, v in overrides.items())
            if overrides else "")
    ax_bar.set_xlabel(panel.get("bar_xlabel", "trajectory")
                      + f"  (colour = whose optimum, as in A{note})", fontsize=7.5)
    ax_bar.set_ylabel(panel.get("bar_ylabel", "peak fold change on that trajectory"),
                      fontsize=7.5)
    ax_bar.set_title("B  Every system sampled along every trajectory\n"
                     "(bar colour = system; outlined = system on its own trajectory)",
                     loc="left", fontsize=8.5)
    ax_bar.legend(frameon=False, fontsize=7, loc="upper right")
    ax_bar.grid(axis="y", color="#eeeeee", lw=0.6, zorder=0)
    for side in ("top", "right"):
        ax_bar.spines[side].set_visible(False)

    tag = (("logaxes" if args.log_axes else "logicle")
           + ("_logy" if yscale == "log" else "")
           + (f"_min{args.min_events}" if args.min_events else "")
           + ("_calibrated" if args.calibrate else "")
           + (f"_max{args.max_decade:g}" if args.max_decade is not None else ""))
    for suffix in (".pdf", ".png"):
        fig.savefig(out / f"trajectory_panel_{tag}{suffix}", dpi=300)
    table = pd.DataFrame(records)
    table.to_csv(out / f"trajectory_panel_{tag}.csv", index=False)
    print(table.pivot(index="system", columns="ratio",
                      values="peak_fold_change_mean").round(1).to_string())
    print("\ndiagonal snapped to, and events in the winning bin:")
    print(table[["system", "ratio", "diagonal_label", "winning_bin",
                 "events_in_peak_bin_per_replicate"]].to_string(index=False))
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
