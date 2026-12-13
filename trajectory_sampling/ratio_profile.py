"""Dose-adjusted ratio profiles and the optimal ratio, from a finished run's cleaned events.

trajectory_sampling.py answers "what does this system do at THIS ratio". This answers
"which ratio is best", which is where the trajectories sampled in the figures come
from. It reads the preprocessed events Notebook 02 wrote -- compensated,
autofluorescence-subtracted, morphology-gated -- not the binned heatmap table, because
the ratio axis needs finer bins than the heatmap grid provides.

Per biological replicate pair (experiment vs control):

 1. Keep cells positive for both markers: above the untransfected control's 99.5th
    percentile on each channel, times `positivity_multiplier`.
 2. log10 ratio = log10(numerator / denominator) minus the two-colour calibration
    offset c, so the ratio axis is molar rather than instrumental. This is ON by
    default here, unlike in trajectory_sampling.py, because a profile is fitted
    within one experiment where the control is chemistry-matched; pass --raw for
    instrumental ratios. Dose is the mean log10 of the two markers, which is the
    total marker a cell received.
 3. Bin cells by ratio (0.25 decade) crossed with dose (0.5 decade). A bin needs
    `min_cells` cells in BOTH conditions. The response is summarised as the mean of
    the logicle-transformed values and then inverse-transformed, which is the
    laboratory's standard convention and what the heatmaps show; a mean taken in
    linear space is dominated by a few bright escapers and understates suppression
    roughly eight-fold.
 4. Dose-adjusted profile: weighted least squares of log2 fold change on ratio bin
    and dose bin as categorical factors, weights 1/(1/n_exp + 1/n_ctrl). Ratio
    effects are read at ONE common reference dose bin, so systems with different
    dose distributions are compared at matched dose rather than being allowed to
    differ because one of them simply reaches brighter cells.
 5. Optimum: argmax of a three-bin cell-weighted moving average over ratio bins
    holding at least `min_profile_cells` cells, refined by a parabola through its
    neighbours. An optimum at the first or last eligible bin is flagged "edge" and
    is NOT extrapolated -- it means the window did not contain the peak.

Across replicates, the optimum and the peak fold change are reported as means with
95% t intervals on the log10 scale, back-transformed. With three replicates the
variance has two degrees of freedom, so t = 4.30 rather than 1.96; intervals are
correspondingly wide and that is honest, not a defect. Systems are compared by
Welch's t test on log10 values with Holm-Bonferroni correction.

The summary.json this writes is what the figure panel drivers read for each system's
optimum and offset.

Usage:
    python ratio_profile.py --config my_config.json --output out/
    python ratio_profile.py --config my_config.json --percentile 50
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from two_colour_calibration import (
    equimolar_offset, logicle_scale, preprocessed, sample_id,
)

DEFAULTS = {
    "response": "FITC-A",
    "direction": None,                      # None = each pair's effect_direction
    "ratio_step": 0.25,
    "dose_step": 0.5,
    "min_cells": 20,
    "min_profile_cells": 150,
    "reference_dose_bin": 9,                # floor(dose / 0.5) = 9  ->  10^4.5-10^5
    "percentile_band": [0, 100],
    "positivity_multiplier": 1.0,
    "calibrate": True,
    "untransfected": "controls_ntf",
}


def ratio_label(log10_ratio: float) -> str:
    return (f"{10 ** log10_ratio:.2g}:1" if log10_ratio >= 0
            else f"1:{10 ** -log10_ratio:.2g}")


def load_config(path) -> dict:
    config = {**DEFAULTS, **json.loads(Path(path).read_text())}
    base = Path(path).resolve().parent
    for system in config["systems"]:
        system.setdefault("control", "controls_tube5")
        system.setdefault("inputs", "heatmap_inputs")
        root = Path(system["root"]).expanduser()
        system["root"] = str(root if root.is_absolute() else (base / root).resolve())
    return config


def thresholds(run_dir, channels, multiplier: float, untransfected: str) -> dict:
    """Positivity cuts from the untransfected control's 99.5th percentile."""
    frame = preprocessed(run_dir, sample_id(run_dir, untransfected))
    return {c: multiplier * float(np.percentile(frame[f"{c}_comp"], 99.5))
            for c in channels}


def positive(frame: pd.DataFrame, cut: dict) -> pd.DataFrame:
    keep = np.ones(len(frame), dtype=bool)
    for channel, value in cut.items():
        keep &= frame[f"{channel}_comp"].to_numpy() > value
    return frame.loc[keep]


def dose_of(frame: pd.DataFrame, numerator: str, denominator: str) -> pd.Series:
    return (np.log10(frame[f"{numerator}_comp"])
            + np.log10(frame[f"{denominator}_comp"])) / 2


def binned_fold_change(experiment, control, config, offset, scale, dose_band=None):
    """Ratio x dose bins with a paired log2 fold change and its weight."""
    num, den = config["numerator"], config["denominator"]
    response, ratio_step, dose_step = (config["response"], config["ratio_step"],
                                       config["dose_step"])
    frames = {}
    for name, frame in (("exp", experiment), ("ctrl", control)):
        a, b = np.log10(frame[f"{num}_comp"]), np.log10(frame[f"{den}_comp"])
        table = pd.DataFrame({
            "rb": np.floor((a - b - offset) / ratio_step).astype(int),
            "db": np.floor((a + b) / 2 / dose_step).astype(int),
            "y": frame[f"{response}_comp_logicle"].to_numpy()})
        frames[name] = table if dose_band is None else table[table.db == dose_band]

    e = frames["exp"].groupby(["rb", "db"])["y"].agg(["mean", "size"])
    c = frames["ctrl"].groupby(["rb", "db"])["y"].agg(["mean", "size"])
    both = e.join(c, lsuffix="_exp", rsuffix="_ctrl", how="inner")
    both = both[(both.size_exp >= config["min_cells"])
                & (both.size_ctrl >= config["min_cells"])].reset_index()
    if both.empty:
        return both.assign(log2fc=[], weight=[], cells=[])
    both["resp_exp"] = scale.inverse(both.mean_exp.to_numpy())
    both["resp_ctrl"] = scale.inverse(both.mean_ctrl.to_numpy())
    both = both[(both.resp_exp > 0) & (both.resp_ctrl > 0)].copy()
    both["log2fc"] = (np.log2(both.resp_ctrl / both.resp_exp)
                      if config["direction"] == "reference_over_sample"
                      else np.log2(both.resp_exp / both.resp_ctrl))
    both["weight"] = 1 / (1 / both.size_exp + 1 / both.size_ctrl)
    both["cells"] = both.size_exp + both.size_ctrl
    return both


def profile(table: pd.DataFrame, config: dict):
    """Ratio effects from log2fc ~ ratio_bin + dose_bin (categorical, WLS).

    Read at the configured reference dose bin, or at the most populated bin when the
    configured one is absent, so every system's profile describes the same dose.
    """
    ratio_step, min_profile = config["ratio_step"], config["min_profile_cells"]
    rbins, dbins = np.sort(table.rb.unique()), np.sort(table.db.unique())
    wanted = config["reference_dose_bin"]
    ref = wanted if wanted in set(dbins) else table.groupby("db").cells.sum().idxmax()
    others = [b for b in dbins if b != ref]

    design = np.zeros((len(table), len(rbins) + len(others)))
    ri = {b: i for i, b in enumerate(rbins)}
    di = {b: i for i, b in enumerate(others)}
    for row, (rb, db) in enumerate(zip(table.rb, table.db)):
        design[row, ri[rb]] = 1
        if db != ref:
            design[row, len(rbins) + di[db]] = 1
    w = np.sqrt(table.weight.to_numpy())
    beta, *_ = np.linalg.lstsq(design * w[:, None], table.log2fc.to_numpy() * w,
                               rcond=None)

    cells = table.groupby("rb").cells.sum().reindex(rbins).to_numpy()
    p = pd.DataFrame({"r": (rbins + 0.5) * ratio_step,
                      "effect_log2": beta[: len(rbins)], "cells": cells})
    p = p[p.cells >= min_profile].sort_values("r").reset_index(drop=True)
    if p.empty:
        return p.assign(smooth_log2=[]), int(ref)
    weights, y = p.cells.to_numpy(dtype=float), p.effect_log2.to_numpy()
    p["smooth_log2"] = [np.average(y[max(i - 1, 0): i + 2],
                                   weights=weights[max(i - 1, 0): i + 2])
                        for i in range(len(p))]
    return p, int(ref)


def optimum(p: pd.DataFrame, ratio_step: float):
    """Peak of the smoothed profile, refined by a parabola; 'edge' when unresolved."""
    s = p.smooth_log2.to_numpy()
    i = int(np.argmax(s))
    if i in (0, len(p) - 1):
        return float(p.r[i]), "edge", float(s[i])
    y0, y1, y2 = s[i - 1: i + 2]
    denom = y0 - 2 * y1 + y2
    shift = np.clip(0.5 * (y0 - y2) / denom, -0.5, 0.5) if denom < 0 else 0.0
    peak = y1 - 0.25 * (y0 - y2) * shift if denom < 0 else y1
    return float(p.r[i] + shift * ratio_step), "interior", float(peak)


def replicate_profiles(system: dict, config: dict, offset: float):
    """One fitted profile per biological replicate of this system's contrast."""
    root = Path(system["root"])
    num, den = config["numerator"], config["denominator"]
    cut = thresholds(root, (num, den), config["positivity_multiplier"],
                     config["untransfected"])
    scale = logicle_scale(root, config["response"])

    comparisons = pd.read_csv(root / "metadata" / "comparisons.csv")
    if "resolution_status" in comparisons:
        comparisons = comparisons[comparisons.resolution_status.fillna("").astype(str)
                                  .str.strip().str.casefold() == "resolved"]
    comparisons = comparisons[comparisons.contrast_group == system["contrast_group"]]
    if comparisons.empty:
        raise SystemExit(f"{root.name}: no comparisons with contrast_group "
                         f"'{system['contrast_group']}'")

    low, high = config["percentile_band"]
    out = []
    for _, row in comparisons.sort_values("biological_replicate").iterrows():
        experiment = positive(preprocessed(root, row.experiment_sample_id), cut)
        control = positive(preprocessed(root, row.control_sample_id), cut)
        window = None
        if (low, high) != (0, 100):
            # one threshold per replicate from both conditions pooled, so the pair is
            # always compared over the same cells
            doses = pd.concat([dose_of(experiment, num, den), dose_of(control, num, den)])
            lo, hi = np.percentile(doses, [low, high])
            experiment, control = (
                f[(dose_of(f, num, den) >= lo) & (dose_of(f, num, den) <= hi)]
                for f in (experiment, control))
            window = (float(lo), float(hi))

        pair_config = config
        if config.get("direction") is None:
            # read the direction from the run, as the pipeline does
            kind = str(row.effect_direction).strip().casefold()
            if kind not in ("activation", "suppression"):
                raise SystemExit(f"{root.name}: effect_direction {row.effect_direction!r} "
                                 "is neither activation nor suppression")
            pair_config = {**config, "direction": "sample_over_reference" if kind == "activation"
                           else "reference_over_sample"}
        elif config["direction"] in ("activation", "suppression"):
            pair_config = {**config, "direction": "sample_over_reference"
                           if config["direction"] == "activation" else "reference_over_sample"}
        table = binned_fold_change(experiment, control, pair_config, offset, scale)
        if table.empty or table.rb.nunique() < 5:
            continue
        p, ref = profile(table, config)
        if len(p) < 3:
            continue
        best, status, peak = optimum(p, config["ratio_step"])
        out.append({"replicate": int(row.biological_replicate), "profile": p,
                    "reference_dose_bin": ref, "optimum_log10": best, "status": status,
                    "peak_log2": peak, "dose_window_log10": window,
                    "n_experiment": int(len(experiment)), "n_control": int(len(control))})
    return out


def t_interval(values):
    """Mean and 95% t interval; two degrees of freedom at n = 3, so t = 4.30."""
    v = np.asarray(values, dtype=float)
    if len(v) < 2:
        return float(v.mean()), float("nan"), float("nan")
    half = stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
    return float(v.mean()), float(v.mean() - half), float(v.mean() + half)


def welch(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = np.sqrt(va + vb)
    dof = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    diff = a.mean() - b.mean()
    half = stats.t.ppf(0.975, dof) * se
    return diff, diff - half, diff + half, float(2 * stats.t.sf(abs(diff / se), dof))


def holm(pvalues):
    order = np.argsort(pvalues)
    adjusted, running = [0.0] * len(pvalues), 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(pvalues) - rank) * pvalues[i]))
        adjusted[i] = running
    return adjusted


def run(config: dict, output: Path) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    summary = {"settings": {k: v for k, v in config.items() if k != "systems"},
               "systems": {}}
    optima = {}

    for system in config["systems"]:
        name, root = system["name"], Path(system["root"])
        offset = 0.0
        if config["calibrate"]:
            offset, _ = equimolar_offset(
                root, config["numerator"], config["denominator"],
                control=system["control"],
                calibration_root=system.get("calibration_root"))
        fitted = replicate_profiles(system, config, offset)
        if not fitted:
            raise SystemExit(f"{name}: no replicate yielded a usable profile")

        for entry in fitted:
            entry["profile"].assign(replicate=entry["replicate"]).to_csv(
                output / f"profile_{name.replace(' ', '_')}_rep{entry['replicate']}.csv",
                index=False)

        best = [e["optimum_log10"] for e in fitted]
        peaks = [e["peak_log2"] for e in fitted]
        mean, lo, hi = t_interval(best)
        peak_mean, peak_lo, peak_hi = t_interval(peaks)
        optima[name] = best
        summary["systems"][name] = {
            "root": str(root),
            "contrast_group": system["contrast_group"],
            "calibration_offset_log10": offset,
            "replicates": [e["replicate"] for e in fitted],
            "optimum_log10_per_replicate": best,
            "optimum_status_per_replicate": [e["status"] for e in fitted],
            "optimum_log10_mean_ci": [mean, lo, hi],
            "optimum_label": ratio_label(mean),
            "optimum_95ci": [ratio_label(lo), ratio_label(hi)],
            "peak_log2_mean_ci": [peak_mean, peak_lo, peak_hi],
            "peak_fold_change_mean": float(2 ** peak_mean),
            "peak_fold_change_95ci": [float(2 ** peak_lo), float(2 ** peak_hi)],
            "reference_dose_bin": fitted[0]["reference_dose_bin"],
            "n_experiment_per_replicate": [e["n_experiment"] for e in fitted],
            "n_control_per_replicate": [e["n_control"] for e in fitted],
        }

    names = list(optima)
    if len(names) > 1:
        tests, raw = [], []
        for a, b in itertools.combinations(names, 2):
            diff, lo, hi, p = welch(optima[a], optima[b])
            tests.append({"a": a, "b": b, "difference_log10": diff,
                          "ci_log10": [lo, hi], "p_raw": p})
            raw.append(p)
        for test, adjusted in zip(tests, holm(raw)):
            test["p_holm"] = adjusted
        summary["comparisons"] = tests

    (output / "summary.json").write_text(json.dumps(summary, indent=2))
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--config", required=True, help="JSON config; copy config_template.json and fill it in")
    parser.add_argument("--output", default="ratio_profile_output")
    parser.add_argument("--percentile", type=float, default=None,
                        help="use the top N%% of transfected cells by total marker "
                             "dose, e.g. 50; overrides the config's percentile_band")
    parser.add_argument("--raw", action="store_true",
                        help="do NOT apply the two-colour offset; report raw intensity "
                             "ratios instead of molar ones")
    args = parser.parse_args()

    config = load_config(args.config)
    if args.percentile is not None:
        config["percentile_band"] = [100 - args.percentile, 100]
    if args.raw:
        config["calibrate"] = False

    summary = run(config, Path(args.output))
    rows = [{"system": name,
             "optimum": entry["optimum_label"],
             "95% CI": f"{entry['optimum_95ci'][0]} - {entry['optimum_95ci'][1]}",
             "status": "/".join(entry["optimum_status_per_replicate"]),
             "peak fold change": round(entry["peak_fold_change_mean"], 2),
             "offset": round(entry["calibration_offset_log10"], 3)}
            for name, entry in summary["systems"].items()]
    print(pd.DataFrame(rows).to_string(index=False))
    for test in summary.get("comparisons", []):
        print(f"  {test['a']} vs {test['b']}: "
              f"{test['difference_log10']:+.3f} decades, Holm p = {test['p_holm']:.3g}")
    print(f"\nwrote {Path(args.output) / 'summary.json'}")


if __name__ == "__main__":
    main()
