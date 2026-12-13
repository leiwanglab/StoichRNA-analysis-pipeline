"""Ratio trajectory panel for any finished run(s), driven by one JSON config.

    python trajectory_panel.py --config my_config.json --output my_panel

What it does, for every system (one contrast group of one run) in the config:

1. bins the run on (numerator, denominator) with the run's own grid
   (bin_trajectories.load_system);
2. finds the system's optimum ratio: the diagonal whose best bin is largest,
   with the depth floor and the spread guard on (or uses `pinned_ratio`);
3. reads EVERY system at EVERY optimum ratio, depth floor on, spread guard off,
   so all systems are compared on equal terms at the same ratios;
4. draws the bars (and, optionally, a scatter of one sample with the ratio bands
   on it) and writes the numbers.

Outputs in --output:
  trajectory_bars.pdf/.png        bars: fold change at each ratio, replicates as circles
  trajectory_scatter.pdf/.png     optional: what a ratio trajectory samples
  trajectory_panel.pdf/.png       both side by side, when the scatter is on
  trajectory_table.csv            every bar: value, replicates, depth, winning bin
  diagonal_profiles.csv           every system's full ratio profile
  run_settings.json               the grid, filters, offsets and config actually used

The config keys are documented in README.md ("trajectory_panel.py config");
config_template.json is a filled-in skeleton. Two configs that rebuild the
manuscript's Figure 2 D/E and Figure 4 D are described in the README.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from bin_trajectories import load_system, parse_ratio, ratio_label  # noqa: E402

BAR_COLOURS = ["#ffffff", "#5b8fc9", "#9b8ac4", "#f0bdd4", "#cfcfcf", "#a6d4a0", "#f2c48d"]
RATIO_COLOURS = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e"]

DEFAULTS = {
    "edge_count": None,          # None = each run's own grid
    "min_depth": 100,            # every member of a bin (both conditions, all replicates)
    "max_cv": 0.15,              # SD of ln fold change across replicates; optimum search only
    "detection_limit": None,     # e.g. 3.0 = raise responses to 3 SD(background)/sqrt(n)
    "untransfected": "controls_ntf",
    "direction": None,           # None = each pair's effect_direction from comparisons.csv
    "calibrate": False,          # True = molar ratios from each system's two-colour control
}

plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 8,
    "axes.linewidth": 0.8, "text.color": "black", "axes.labelcolor": "black",
    "axes.edgecolor": "black", "xtick.color": "black", "ytick.color": "black"})


def resolve(base: Path, value) -> Path:
    p = Path(str(value)).expanduser()
    return p if p.is_absolute() else (base / p).resolve()


def load_config(path: Path) -> dict:
    config = {**DEFAULTS, **json.loads(path.read_text())}
    for key in ("numerator", "denominator", "systems"):
        if key not in config:
            raise SystemExit(f"config is missing {key!r}")
    names = [s["name"] for s in config["systems"]]
    if len(set(names)) != len(names):
        raise SystemExit(f"system names must be unique: {names}")
    for s in config["systems"]:
        s["root"] = resolve(path.parent, s["root"])
        if s.get("calibration_root"):
            s["calibration_root"] = resolve(path.parent, s["calibration_root"])
    config.setdefault("panel", {})
    return config


def offsets_for(config) -> dict:
    out = {}
    for s in config["systems"]:
        out[s["name"]] = 0.0
        if config["calibrate"]:
            from two_colour_calibration import equimolar_offset
            if not s.get("control"):
                raise SystemExit(f"{s['name']}: calibrate is true but the system names no "
                                 "'control' (suffix of the 1:1 two-colour control sample id)")
            out[s["name"]], _ = equimolar_offset(
                s.get("calibration_root") or s["root"], config["numerator"],
                config["denominator"], control=s["control"])
            print(f"{s['name']}: two-colour offset c = {out[s['name']]:+.4f} decades")
    return out


def build(config):
    calibrated = bool(config["calibrate"])
    offsets = offsets_for(config)
    systems = {}
    for s in config["systems"]:
        systems[s["name"]] = load_system(
            s["root"], s["contrast_group"], config["numerator"], config["denominator"],
            name=s["name"], edge_count=config["edge_count"], max_decade=s.get("max_decade"),
            direction=config["direction"], detection_limit=config["detection_limit"],
            untransfected=config["untransfected"], offset=offsets[s["name"]],
            slice_channel=config.get("slice_channel"), slice_bin=config.get("slice_bin"),
            slice_edge_count=config.get("slice_edge_count"))

    widths = {round(sy.width, 6) for sy in systems.values()}
    if len(widths) > 1:
        raise SystemExit(f"systems are binned at different widths {sorted(widths)}; "
                         "set edge_count in the config so they share one grid")

    md, cv = int(config["min_depth"]), config["max_cv"]
    # 1. each ratio-defining system's own optimum (or its pinned ratio)
    groups = []                  # [log10 ratio in reported units, colour, [owner names], edge?]
    for s in config["systems"]:
        if not s.get("defines_ratio", True):
            continue
        sy = systems[s["name"]]
        if s.get("pinned_ratio") is not None:
            k = sy.diagonal_for(parse_ratio(s["pinned_ratio"]), calibrated)
            best, how = sy.peak(k, md, None), "pinned"
            at_edge = False
        else:
            best = sy.optimum(md, cv)
            if best is None:
                raise SystemExit(f"{s['name']}: no diagonal has a bin with depth >= {md} and "
                                 f"cv <= {cv}. Lower min_depth/max_cv, or pin a ratio.")
            k, how, at_edge = best["k"], "optimum", best["at_edge"]
        r = sy.molar(k) if calibrated else sy.raw(k)
        print(f"{s['name']:28s} {how:8s} {ratio_label(r):>8s}  "
              + (f"{best['fold_change']:7.2f}x  depth {best['depth']:5d}  cv {best['cv']:.3f}"
                 if best else "no eligible bin")
              + ("   WARNING: edge of the window, not an interior optimum" if at_edge else ""))
        hit = next((g for g in groups if abs(g[0] - r) < sy.width / 2), None)
        if hit:
            hit[2].append(s["name"])
            hit[3] = hit[3] or at_edge
        else:
            groups.append([r, None, [s["name"]], at_edge])
    if not groups:
        raise SystemExit("no system defines a ratio: set defines_ratio true on at least one")
    colours = config["panel"].get("ratio_colours", RATIO_COLOURS)
    for i, g in enumerate(groups):
        g[1] = colours[i % len(colours)]

    # 2. every system read at every ratio, spread guard off
    rows = []
    for r, colour, owners, at_edge in groups:
        for s in config["systems"]:
            sy = systems[s["name"]]
            k = sy.diagonal_for(r, calibrated)
            b = sy.peak(k, md, None)
            eligible = [x["fold_change"] for x in sy.bins_on(k) if x["depth"] >= md]
            rows.append({
                "ratio": ratio_label(r), "ratio_log10": round(r, 4),
                "ratio_units": "molar" if calibrated else "raw intensity",
                "defined_by": " / ".join(owners), "optimum_at_window_edge": at_edge,
                "system": s["name"], "slice": sy.slice_label,
                "diagonal_used_raw": ratio_label(sy.raw(k)),
                "fold_change": b["fold_change"] if b else np.nan,
                "replicates": [float(round(v, 3)) for v in b["per_replicate"]] if b else [],
                "se_log": b["se_log"] if b else np.nan, "cv": b["cv"] if b else np.nan,
                "depth": b["depth"] if b else 0,
                "median_on_diagonal": float(np.median(eligible)) if eligible else np.nan,
                f"{config['numerator']}_bin_decades": sy.bin_decades(b["numerator_bin"]) if b else None,
                f"{config['denominator']}_bin_decades": sy.bin_decades(b["denominator_bin"]) if b else None,
                "colour": s.get("colour"), "ratio_colour": colour})
    table = pd.DataFrame(rows)
    profiles = pd.concat([sy.profile(md) for sy in systems.values()], ignore_index=True)
    return systems, groups, table, profiles, offsets


# --------------------------------------------------------------------------- plots
def draw_bars(ax, config, groups, table):
    panel = config["panel"]
    names = [s["name"] for s in config["systems"]]
    yscale = panel.get("yscale", "linear")
    n = len(names)
    span, pitch = panel.get("bar_span", 0.58), panel.get("group_pitch", 0.70)
    slot = span / n
    width = min(slot * 0.82, panel.get("max_bar_width", 0.16))
    for i, s in enumerate(config["systems"]):
        colour = s.get("colour") or BAR_COLOURS[i % len(BAR_COLOURS)]
        for g, (r, _, _, _) in enumerate(groups):
            row = table[(table.system == s["name"]) & (table.ratio == ratio_label(r))].iloc[0]
            x = g * pitch + (i - (n - 1) / 2) * slot
            if not np.isfinite(row.fold_change):
                ax.text(x, 1.0 if yscale == "log" else 0, "n/a", ha="center", va="bottom",
                        fontsize=5, rotation=90)
                continue
            base = 1.0 if yscale == "log" else 0.0
            ax.bar(x, row.fold_change - base, width, bottom=base, color=colour,
                   edgecolor="black", linewidth=0.6, zorder=2,
                   label=s["name"] if g == 0 else None)
            reps = np.asarray(row.replicates, float)
            lo, hi = row.fold_change * np.exp(-row.se_log), row.fold_change * np.exp(row.se_log)
            ax.errorbar(x, row.fold_change, yerr=[[row.fold_change - lo], [hi - row.fold_change]],
                        fmt="none", ecolor="black", elinewidth=0.6, capsize=1.6,
                        capthick=0.6, zorder=3)
            ax.scatter(np.full(len(reps), x), reps, s=6, facecolors="none",
                       edgecolors="black", linewidths=0.5, zorder=4, clip_on=False)
            top = max(hi, reps.max())
            ax.text(x, top * 1.08 if yscale == "log" else top * 1.04, f"{row.fold_change:.1f}",
                    ha="center", va="bottom", fontsize=panel.get("value_fontsize", 5.5))
    half = span / 2 + 0.07
    ax.set_xlim(-half, (len(groups) - 1) * pitch + half)
    ax.set_xticks([g * pitch for g in range(len(groups))])
    prefix = panel.get("bar_tick_prefix", "")
    ax.set_xticklabels([f"{prefix}{ratio_label(r)}" for r, _, _, _ in groups])
    for tick, (_, colour, _, _) in zip(ax.get_xticklabels(), groups):
        tick.set_color(colour)
    units = "" if not config["calibrate"] else "  (molar)"
    ax.set_xlabel(panel.get("bar_xlabel", f"{config['numerator']} : {config['denominator']}") + units)
    ax.set_ylabel(panel.get("bar_ylabel", "Fold change"))
    top = np.nanmax([max(np.nanmax(r) if len(r) else 0, f) for r, f in
                     zip(table.replicates, table.fold_change.fillna(0))])
    if yscale == "log":
        ax.set_yscale("log")
        ax.set_ylim(0.85, top * 2.2)
        ticks = [t for t in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000) if t <= top * 2.2]
        ax.set_yticks(ticks)
        ax.set_yticklabels([f"{t}x" for t in ticks])
        ax.axhline(1.0, color="#808080", lw=0.6, ls=(0, (3, 3)), zorder=1)
    else:
        ax.set_ylim(0, top * 1.25)
        ax.set_yticks(ax.get_yticks())
        ax.set_yticklabels([f"{v:g}x" for v in ax.get_yticks()])
        ax.set_ylim(0, top * 1.25)
    ax.legend(frameon=False, fontsize=panel.get("legend_fontsize", 5.8),
              ncol=panel.get("legend_columns", 2), loc="lower left",
              bbox_to_anchor=(-0.02, 1.0), handlelength=0.9, handleheight=0.9,
              handletextpad=0.4, columnspacing=0.9, labelspacing=0.3, borderaxespad=0)
    if panel.get("show_slice", True) and table.slice.iloc[0]:
        ax.text(1.0, 1.0, table.slice.iloc[0], transform=ax.transAxes, ha="right",
                va="bottom", fontsize=panel.get("legend_fontsize", 5.8) + 0.5)
    ax.grid(False)
    ax.spines[["top", "right"]].set_visible(False)


class Scale:
    """The run's own fitted logicle for one channel, for display."""

    def __init__(self, root: Path, channel: str):
        from cytoflow.utility.logicle_ext.Logicle import Logicle
        params = json.loads((root / "notebook_analysis" / "gating" / "logicle_parameters.json").read_text())
        spec = next(p for p in params if p["channel"] == channel)
        self._lg = Logicle(spec["T"], spec["W"], spec["M"], spec["A"])
        self._lo = spec["lower_bound"] * (1 - 1e-9) + 1e-6
        self._hi = spec["upper_bound"] * (1 - 1e-9)

    def display(self, values):
        v = np.clip(np.atleast_1d(np.asarray(values, float)), self._lo, self._hi)
        return np.array([self._lg.scale(float(x)) for x in v])

    def ticks(self, decades):
        major = [0.0] + [10.0 ** d for d in decades]
        labels = ["0"] + [f"$10^{{{d}}}$" for d in decades]
        placed = self.display(major)
        kept = placed[0]
        for i in range(1, len(labels)):
            if placed[i] - kept < 0.025:
                labels[i] = ""
            else:
                kept = placed[i]
        minor = [m * 10.0 ** d for d in (2, *decades[:-1]) for m in range(2, 10)]
        return placed, labels, self.display(minor + [1e2, -1e2, -5e2, -1e3])


def draw_scatter(ax, config, systems, groups):
    """One sample's cells on the run's logicle axes, with each ratio's band.
    Illustration only: no quantity here is carried into the bars."""
    panel = config["panel"]
    name = panel.get("scatter_system", config["systems"][0]["name"])
    sy = systems[name]
    sample = panel.get("scatter_sample") or sy.pairs.experiment_sample_id.iloc[0]
    path = sy.root / "notebook_analysis" / "events" / "preprocessed" / f"{sample}.parquet"
    num, den = config["numerator"], config["denominator"]
    columns = [f"{num}_comp", f"{den}_comp"]
    if sy.slice_channel:
        columns.append(f"{sy.slice_channel}_comp")
    df = pd.read_parquet(path, columns=columns)
    if sy.slice_channel:
        # a three-marker run: show only the cells at the level being held
        lo, hi = sy.slice_decades
        held = df[f"{sy.slice_channel}_comp"]
        df = df[(held >= 10 ** lo) & (held < 10 ** hi)]
    points = int(panel.get("scatter_points", 25000))
    if len(df) > points:
        df = df.sample(points, random_state=0)
    x_is_num = panel.get("scatter_x", "numerator") == "numerator"
    xc, yc = (num, den) if x_is_num else (den, num)
    sx, sy_ = Scale(sy.root, xc), Scale(sy.root, yc)
    ax.scatter(sx.display(df[f"{xc}_comp"]), sy_.display(df[f"{yc}_comp"]), s=1.2,
               c="#c9c9c9", linewidths=0, rasterized=True, zorder=1)
    floor, top = panel.get("axis_floor", -1.5e3), panel.get("axis_top", 10 ** 6.5)
    xs = np.logspace(2, np.log10(top), 400)
    band = 10 ** (sy.width / 2)
    for r, colour, owners, _ in groups:
        k = sy.diagonal_for(r, bool(config["calibrate"]))
        ratio = 10 ** sy.raw(k)          # bands sit on the RAW diagonal actually sampled
        ys = xs / ratio if x_is_num else xs * ratio
        ax.fill_between(sx.display(xs), sy_.display(ys / band), sy_.display(ys * band),
                        color=colour, alpha=0.22, linewidth=0, zorder=2)
        ax.plot(sx.display(xs), sy_.display(ys), color=colour, lw=1.6, zorder=3,
                label=f"{ratio_label(r)}   {' / '.join(owners)}")
    decades = tuple(panel.get("tick_decades", (3, 4, 5, 6)))
    for axis, scale, setter in ((ax.xaxis, sx, ax.set_xlim), (ax.yaxis, sy_, ax.set_ylim)):
        major, labels, minor = scale.ticks(decades)
        axis.set_ticks(major)
        axis.set_ticklabels(labels)
        axis.set_ticks(minor, minor=True)
        setter(scale.display(floor)[0], scale.display(top)[0])
    default_x, default_y = (panel.get("numerator_label", num), panel.get("denominator_label", den))
    if not x_is_num:
        default_x, default_y = default_y, default_x
    ax.set_xlabel(panel.get("scatter_xlabel", default_x))
    ax.set_ylabel(panel.get("scatter_ylabel", default_y))
    ax.legend(frameon=False, fontsize=6.5, loc="upper left", handlelength=1.1,
              borderaxespad=0.3, handletextpad=0.5, labelspacing=0.35)
    if sy.slice_channel and panel.get("show_slice", True):
        ax.set_title(f"cells in {sy.slice_label}", fontsize=6.5, loc="left")
    ax.grid(False)
    ax.spines[["top", "right"]].set_visible(False)


def save(fig, out: Path, stem: str, dpi: int):
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{stem}.{ext}", dpi=dpi)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--config", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    config = load_config(args.config.resolve())
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)

    systems, groups, table, profiles, offsets = build(config)
    panel = config["panel"]
    dpi = int(panel.get("dpi", 400))

    fig, ax = plt.subplots(figsize=tuple(panel.get("bars_figsize", (3.4, 3.1))), layout="constrained")
    draw_bars(ax, config, groups, table)
    save(fig, out, "trajectory_bars", dpi)
    if panel.get("scatter", True):
        fig, ax = plt.subplots(figsize=tuple(panel.get("scatter_figsize", (3.3, 3.3))), layout="constrained")
        draw_scatter(ax, config, systems, groups)
        save(fig, out, "trajectory_scatter", dpi)
        fig = plt.figure(figsize=tuple(panel.get("figsize", (8.27, 3.4))), layout="constrained")
        a, b = fig.subplots(1, 2)
        draw_scatter(a, config, systems, groups)
        draw_bars(b, config, groups, table)
        save(fig, out, "trajectory_panel", dpi)

    table.drop(columns=["colour", "ratio_colour"]).to_csv(out / "trajectory_table.csv", index=False)
    profiles.to_csv(out / "diagonal_profiles.csv", index=False)
    any_sys = next(iter(systems.values()))
    settings = {
        "config": str(args.config.resolve()),
        "bin_width_decades": any_sys.width, "edge_count": any_sys.edge_count,
        "first_edge_decade": any_sys.first_decade,
        "window_top_decade": {n: s.max_decade for n, s in systems.items()},
        "min_depth": config["min_depth"], "max_cv_for_optimum": config["max_cv"],
        "detection_limit": config["detection_limit"],
        "ratio_units": "molar" if config["calibrate"] else "raw intensity",
        "offsets": offsets,
        "directions": {n: sorted(s.pairs.direction.unique()) for n, s in systems.items()},
        "replicates": {n: list(s.pairs.biological_replicate) for n, s in systems.items()},
        "slice": ({"channel": config.get("slice_channel"), "bin": config.get("slice_bin"),
                   "edge_count": config.get("slice_edge_count"),
                   "decades": {n: list(s.slice_decades) for n, s in systems.items()},
                   "label": any_sys.slice_label}
                  if config.get("slice_channel") else None),
    }
    (out / "run_settings.json").write_text(json.dumps(settings, indent=2))

    show = table.pivot(index="system", columns="ratio", values="fold_change")
    show = show[[ratio_label(r) for r, _, _, _ in groups]].reindex([s["name"] for s in config["systems"]])
    print("\nfold change, every system at every ratio "
          f"({any_sys.width:g}-decade bins, depth >= {config['min_depth']}"
          + (f"; {any_sys.slice_label}" if any_sys.slice_label else "") + "):")
    print(show.round(2).to_string())
    print("\nThe optimum search uses only bins passing max_cv; the bars read every ratio with "
          "that guard off,\nso a system's own bar can exceed the value printed for its optimum.")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
