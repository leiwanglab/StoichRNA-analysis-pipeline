"""Trajectory panel, two-marker system on plain log axes with calibrated ratios (Figure 4).

Same idea as figure2_trajectory_panel.py, with three deliberate differences, each of
which changes the number reported:

 1. The trajectory is NOT taken from a fitted single-cell profile. Every diagonal
    the grid offers is scored and the best one wins, so this script needs no
    summary.json. A contrast can still be pinned with `pinned_ratio` in the config
    or --ratio.
 2. The estimator is `pooled`: a bin's value is the ratio of the replicate-averaged
    linear responses, reference / sample. The Figure 2 panel instead takes the
    geometric mean of the per-replicate paired fold changes. On thin bins these
    differ by tens of percent -- one round at 1:1 reads 15.4x if each replicate
    picks its own best bin, 10.0x pooled -- so the two panels are not interchangeable
    and the estimator is written into every output table.
 3. Calibration is ON by default. These contrasts come from one day, from one
    preparation, with a chemistry-matched two-colour control for each arm, so the
    offsets separate marker brightness from stoichiometry rather than adding
    cross-experiment noise. Pass --raw to report instrumental ratios instead, which
    is what you want when a trajectory must be traceable on the rendered heatmap.

Panel A is plain log axes, on which a fixed ratio is a straight diagonal everywhere;
non-positive events are dropped from the illustration only. As in Figure 2, nothing
in A is carried into B.

Error bars here are the standard error of the replicate values in LINEAR units,
matching the published panel. figure2_trajectory_panel.py takes its error on the log
scale instead, giving asymmetric bars.

Usage:
    python figure4_trajectory_panel.py --config my_config.json \
        --output figure4_panel
    python figure4_trajectory_panel.py --config my_config.json --raw
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from ratio_profile import load_config  # noqa: E402
from trajectory_sampling import (  # noqa: E402
    load_bins, load_rebinned, parse_ratio, peak_on_diagonal, ratio_label,
    scan_diagonals, snap,
)
from two_colour_calibration import equimolar_offset  # noqa: E402

plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,      # editable text in Illustrator
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "lines.linewidth": 1.0,
})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--config", required=True)
    parser.add_argument("--output", default="figure4_trajectory_panel")
    parser.add_argument("--raw", action="store_true",
                        help="report raw intensity ratios instead of calibrating")
    parser.add_argument("--min-events", type=int, default=None)
    parser.add_argument("--min-depth", type=int, default=None,
                        help="a bin needs this many events in its THINNEST member")
    parser.add_argument("--ratio", action="append", default=[], metavar="NAME=RATIO",
                        help="pin a trajectory; repeatable")
    parser.add_argument("--only", action="append", default=[], metavar="TEXT",
                        help="keep contrasts whose name contains TEXT; repeatable")
    parser.add_argument("--max-decade", type=float, default=None,
                        help="keep only bins whose upper edge is <= 10^this on BOTH "
                             "axes, matching a cropped heatmap render")
    args = parser.parse_args()

    config = load_config(args.config)
    panel = config.get("panel", {})
    bin_decades = config.get("bin_decades", 0.5)
    direction = config.get("direction", "reference_over_sample")
    source = config.get("source", "heatmap_inputs")
    min_depth = (args.min_depth if args.min_depth is not None
                 else config.get("min_depth", 0))
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)

    selected = config["systems"]
    if args.only:
        selected = [s for s in selected
                    if any(t.lower() in s["name"].lower() for t in args.only)]
        if not selected:
            raise SystemExit(f"no contrast matches {args.only}; have "
                             f"{[s['name'] for s in config['systems']]}")

    overrides = {s["name"]: s["pinned_ratio"] for s in selected if s.get("pinned_ratio")}
    for item in args.ratio:
        key, _, value = item.partition("=")
        overrides[key.strip()] = value.strip()

    bins, offsets = {}, {}
    for system in selected:
        name, root = system["name"], Path(system["root"])
        window = (args.max_decade if args.max_decade is not None
                  else system.get("max_decade"))
        if source == "rebin":
            bins[name] = load_rebinned(
                root, system["contrast_group"],
                edge_count=config.get("edge_count", 9),
                x_channel=config["denominator"], y_channel=config["numerator"],
                max_decade=window, min_events=args.min_events or 0,
                direction=direction)
        else:
            bins[name] = load_bins(root, system.get("inputs", "heatmap_inputs"),
                                   bin_decades=bin_decades, min_events=args.min_events,
                                   x_axis=config.get("x_axis", 0),
                                   y_axis=config.get("y_axis", 1),
                                   max_decade=window)
        offsets[name] = 0.0
        if not args.raw:
            offsets[name], _ = equimolar_offset(
                root, config["numerator"], config["denominator"],
                control=system.get("control", "controls_tube5"),
                calibration_root=system.get("calibration_root"))
            print(f"{name}: two-colour offset {offsets[name]:+.3f} decades")

    # every diagonal, as a ratio-response profile, and the winner on it
    profile, trajectory = [], {}
    for system in selected:
        name = system["name"]
        table = scan_diagonals(bins[name], offset=offsets[name], estimator="pooled",
                               min_depth=min_depth, direction=direction)
        if table.empty:
            raise SystemExit(f"{name}: no diagonal has an eligible bin")
        profile.append(table.assign(contrast=name))
        trajectory[name] = (
            snap(parse_ratio(overrides[name]) + offsets[name], bin_decades)
            if name in overrides
            else float(table.loc[table.value.idxmax(), "diagonal_log10_raw"]))
    pd.concat(profile).to_csv(out / "diagonal_profile.csv", index=False)

    groups = [s["name"] for s in selected]
    colours = {s["name"]: s.get("colour", "#777777") for s in selected}
    bin_decades = next(iter(bins.values())).bin_decades

    # B holds only a couple of groups, so it gets no more width than A - at 2:1 the
    # bars stretch into slabs.
    fig = plt.figure(figsize=tuple(panel.get("figsize", (6.9, 2.8))), layout="constrained")
    axes = fig.subplot_mosaic([["A", "B"]], width_ratios=[1, 0.92])
    ax_map, ax_bar = axes["A"], axes["B"]

    # ---- A: illustration only -------------------------------------------------------
    scatter_system = next(s for s in config["systems"]
                          if s["name"] == panel.get("scatter_system", groups[0]))
    events = pd.read_parquet(Path(scatter_system["root"]) / panel["scatter_file"])
    rng = np.random.default_rng(0)
    points = min(int(panel.get("scatter_points", 12000)), len(events))
    sample = events.iloc[rng.choice(len(events), size=points, replace=False)]
    x = sample[f"{config['denominator']}_comp"].to_numpy()
    y = sample[f"{config['numerator']}_comp"].to_numpy()
    keep = (x > 0) & (y > 0)
    ax_map.scatter(x[keep], y[keep], s=1.2, c="#9a9a9a", alpha=0.3, lw=0, rasterized=True)

    lo, hi = panel.get("log_axis_range", [10 ** 2.6, 10 ** 6.0])
    edge = np.array([lo, hi])
    band = 10 ** (bin_decades / 2)
    for owner in groups:
        ratio = 10 ** (trajectory[owner] - offsets[owner])
        ax_map.fill_between(edge, edge * ratio / band, edge * ratio * band,
                            color=colours[owner], alpha=0.16, lw=0)
        ax_map.plot(edge, edge * ratio, color=colours[owner], lw=1.3,
                    label=f"{ratio_label(trajectory[owner] - offsets[owner])}  ({owner})")
    ax_map.set_xscale("log")
    ax_map.set_yscale("log")
    ax_map.set_xlim(lo, hi)
    ax_map.set_ylim(lo, hi)
    ax_map.set_xlabel(panel.get("x_label", config["denominator"]))
    ax_map.set_ylabel(panel.get("y_label", config["numerator"]))
    ax_map.set_title("A", loc="left", fontweight="bold")
    legend = ax_map.legend(fontsize=5.8, loc="upper left", labelcolor="linecolor",
                           handlelength=1.1, handletextpad=0.5, framealpha=0.92,
                           borderpad=0.35, labelspacing=0.3)
    legend.get_frame().set(facecolor="white", edgecolor="#cccccc", linewidth=0.4)
    for side in ("top", "right"):
        ax_map.spines[side].set_visible(False)

    # ---- B: the bars ----------------------------------------------------------------
    width, records = 0.52 / len(selected), []
    for offset_index, system in enumerate(selected):
        name = system["name"]
        xs, heights, errs, reps = [], [], [], []
        for group_index, owner in enumerate(groups):
            owner_ratio = trajectory[owner] - offsets[owner]        # calibrated ratio
            here = snap(owner_ratio + offsets[name], bin_decades)
            found = peak_on_diagonal(bins[name], here, estimator="pooled",
                                     min_depth=min_depth, direction=direction)
            values = np.asarray(found["per_replicate"], float)
            values = values[np.isfinite(values)]
            xs.append(group_index + (offset_index - (len(selected) - 1) / 2) * width)
            heights.append(found["value"])
            errs.append(float(values.std(ddof=1) / np.sqrt(len(values)))
                        if len(values) > 1 else 0.0)
            reps.append(values)
            records.append({
                "trajectory_of": owner,
                "ratio": ratio_label(trajectory[owner] - offsets[owner]),
                "diagonal_used_here": ratio_label(here - offsets[name]),
                "contrast": name, "estimator": "pooled",
                "winning_bin": found["bin"],
                "peak_fold_change_mean": found["value"],
                "peak_fold_change_per_replicate": values.tolist()})
        own = [owner == name for owner in groups]
        ax_bar.bar(xs, heights, width, yerr=errs, capsize=1.8, color=colours[name],
                   label=name, edgecolor=["black" if o else "none" for o in own],
                   linewidth=[0.7 if o else 0 for o in own], zorder=2,
                   error_kw={"lw": 0.7, "zorder": 4})
        for px, values, height, err in zip(xs, reps, heights, errs):
            ax_bar.scatter([px] * len(values), values, facecolors="white",
                           edgecolors="#444444", s=7, lw=0.4, zorder=5)
            crown = max([height + err, *values]) if len(values) else height
            ax_bar.annotate(f"{height:.1f}x", (px, crown), fontsize=6, ha="center",
                            va="bottom", xytext=(0, 4), textcoords="offset points",
                            zorder=6)

    top = float(np.nanmax([r["peak_fold_change_mean"] for r in records])) * 1.35
    ticks = [t for t in (0, 5, 10, 15, 20, 25, 30, 40, 50) if t <= top]
    ax_bar.set_yticks(ticks, [f"{t}x" for t in ticks])
    ax_bar.set_ylim(0, top)
    ax_bar.axhline(1, color="#bbbbbb", lw=0.8, ls=":")
    ax_bar.set_xticks(range(len(groups)),
                      [ratio_label(trajectory[g] - offsets[g]) for g in groups])
    for tick, owner in zip(ax_bar.get_xticklabels(), groups):
        tick.set_color(colours[owner])
        tick.set_fontweight("bold")
    ax_bar.set_xlabel(panel.get("bar_xlabel", "marker ratio")
                      + ("" if args.raw else ", calibrated"))
    ax_bar.set_ylabel(panel.get("bar_ylabel", "peak suppression, CTRL / EXP"))
    ax_bar.set_title("B", loc="left", fontweight="bold")
    ax_bar.legend(frameon=False, fontsize=6, loc="upper right", handlelength=1.1,
                  handletextpad=0.5, labelspacing=0.3)
    ax_bar.grid(axis="y", color="#eeeeee", lw=0.4, zorder=0)
    for side in ("top", "right"):
        ax_bar.spines[side].set_visible(False)

    tag = (("_raw" if args.raw else "")
           + ("_" + "_".join(t.replace("/", "") for t in args.only) if args.only else "")
           + (f"_min{args.min_events}" if args.min_events else "")
           + (f"_max{args.max_decade:g}" if args.max_decade is not None else ""))
    for suffix in (".pdf", ".png"):
        fig.savefig(out / f"trajectory_panel{tag}{suffix}", dpi=300)

    pinned = ", ".join(f"{k} pinned to {v}" for k, v in overrides.items() if k in groups)
    parts = [
        panel.get("caption_lead", "Ratio trajectories."),
        f"(A) Single cells from one transfection, by {panel.get('x_label', 'x marker')} "
        f"and {panel.get('y_label', 'y marker')}. Both axes are logarithmic, so a fixed "
        f"ratio is a diagonal band (shaded, +/- {bin_decades / 2:g} decade); bands mark "
        "the trajectories scored in B. Illustration only; no quantity in A is carried "
        "into B.",
        "Ratios are intensity ratios on the heatmap's own axes." if args.raw else
        "Ratios are calibrated to each round's own two-colour control, a 1:1 "
        "co-transfection of the two markers matched in chemistry to that round, fitted "
        "by orthogonal distance regression; this separates marker brightness from "
        "stoichiometry (offsets "
        + ", ".join(f"{v:+.2f} decades for {k}" for k, v in offsets.items()) + ").",
        "(B) Peak fold change on each trajectory, taken as the largest heatmap bin on "
        "that diagonal using the pooled estimator (ratio of replicate-averaged linear "
        "responses); open circles are the biological replicates at that bin, error bars "
        "s.e.m. Bar colour denotes the contrast, outlined bars a contrast on its own "
        "trajectory, and x-axis labels are coloured to match the bands in A.",
        (f"Bins are limited to 10^{args.max_decade:g} on both axes"
         if args.max_decade is not None else "Bins span the full measured range")
        + "; underflow bins and bins with a non-positive response are excluded"
        + (f"; {pinned}." if pinned else "."),
    ]
    caption = " ".join(parts)
    (out / f"trajectory_panel{tag}_caption.txt").write_text(caption + "\n")
    table = pd.DataFrame(records)
    table.to_csv(out / f"trajectory_panel{tag}.csv", index=False)
    print(table.pivot(index="contrast", columns="ratio",
                      values="peak_fold_change_mean").round(1).to_string())
    print("\ncaption:\n" + caption)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
