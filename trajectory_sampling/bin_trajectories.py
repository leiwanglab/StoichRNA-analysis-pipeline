"""Bin grid and ratio trajectories for one contrast group of a finished run.

This is the engine behind `trajectory_panel.py` and notebook 05. It needs only a
finished Notebook 02 run (metadata/ and notebook_analysis/events/preprocessed/)
and the names of two input channels. Everything else is read from the run:

* the bin grid (edge window and edge_count) from metadata/experiment.yaml, unless
  you override edge_count;
* the EXP/CTRL pairs, their biological replicates and each pair's effect
  direction from metadata/comparisons.csv (unresolved rows are skipped);
* the response channel and its fitted logicle from the run.

Bins are formed exactly as the pipeline forms them (rebin_finished_run): compensated
linear values on edges [0] + 10**linspace(lo, hi, edge_count), negatives folded into
bin 1, response = mean of the logicle response inverted to linear.

A bin's fold change is the geometric mean over biological replicates of the paired
fold change (CTRL/EXP for suppression, EXP/CTRL for activation). A bin counts only
when every replicate pair has both members present and positive.

Ratios. Both axes are logarithmic, so cells at one ratio numerator:denominator lie
on a diagonal of the grid. Diagonal k holds bins with
    numerator_index - denominator_index = k,   raw log10 ratio = k * w
where w is the bin width in decades. With a two-colour offset c (log10 intensity
ratio numerator:denominator at 1:1 molar, from two_colour_calibration), the molar
log10 ratio is k * w - c.

The underflow bin (index 1: below the first edge, and all negative values) is never
used; its near-zero responses make arbitrary fold changes.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

import rebin_finished_run as rb

FIRST_REAL_BIN = 2          # bin 1 is the underflow catch-all


def ratio_label(log10_ratio: float) -> str:
    """0.5 -> '3.2:1', -0.5 -> '1:3.2'."""
    if not np.isfinite(log10_ratio):
        return "n/a"
    v = 10 ** abs(log10_ratio)
    text = f"{v:.2g}" if v < 100 else f"{v:.0f}"
    return f"{text}:1" if log10_ratio >= 0 else f"1:{text}"


def parse_ratio(value) -> float:
    """'3:1', '1:4', '3.2' (a ratio) or a number (already log10) -> log10 ratio."""
    if isinstance(value, (int, float)):
        return float(value)
    text = str(value).strip()
    if ":" in text:
        a, b = (float(t) for t in text.split(":"))
        return float(np.log10(a / b))
    return float(np.log10(float(text)))


def _direction(value, override=None) -> str:
    text = str(override if override is not None else value).strip().casefold()
    if text in ("activation", "sample_over_reference"):
        return "activation"
    if text in ("suppression", "reference_over_sample"):
        return "suppression"
    raise ValueError(f"effect direction {value!r} is neither activation nor suppression")


@dataclass
class System:
    """One contrast group of one run, binned on (numerator, denominator)."""

    name: str
    root: Path
    contrast_group: str
    numerator: str
    denominator: str
    response: str
    pairs: pd.DataFrame                  # one row per biological replicate pair
    grids: dict                          # sample_id -> binned frame
    inputs: list
    edge_count: int
    first_decade: float
    width: float                         # bin width, decades
    top_bin: int                         # highest bin index inside the window
    max_decade: float
    detection_sd: float | None = None    # background SD of the response, if censoring
    detection_multiplier: float | None = None
    offset: float = 0.0                  # two-colour offset c (0 = raw intensity ratios)
    slice_channel: str | None = None     # three-marker runs: the marker held at one level
    slice_bin: int | None = None
    slice_decades: tuple | None = None   # (low, high) log10 edges of that level
    cache: dict = field(default_factory=dict, repr=False)

    # -- geometry -----------------------------------------------------------------
    def bin_decades(self, index: int) -> tuple[float, float]:
        lo = self.first_decade + (index - FIRST_REAL_BIN) * self.width
        return lo, lo + self.width

    def bin_centre(self, index: int) -> float:
        return float(np.mean(self.bin_decades(index)))

    @property
    def slice_label(self) -> str:
        """'PB450-A slice 6 (10^5.00-10^5.50)', or '' on a two-marker run."""
        if self.slice_channel is None:
            return ""
        lo, hi = self.slice_decades
        return f"{self.slice_channel} slice {self.slice_bin} (10^{lo:.2f}-10^{hi:.2f})"

    def raw(self, k: int) -> float:
        return k * self.width

    def molar(self, k: int) -> float:
        return k * self.width - self.offset

    def diagonal_for(self, log10_ratio: float, calibrated: bool) -> int:
        """Nearest diagonal to a ratio; `calibrated` says whether it is molar."""
        raw = log10_ratio + (self.offset if calibrated else 0.0)
        return int(np.floor(raw / self.width + 0.5))

    def diagonals(self) -> range:
        span = self.top_bin - FIRST_REAL_BIN
        return range(-span, span + 1)

    # -- bins ---------------------------------------------------------------------
    def bins_on(self, k: int) -> list[dict]:
        """Every complete bin on diagonal k, with its per-replicate fold changes."""
        if k in self.cache:
            return self.cache[k]
        num_pos, den_pos = self.inputs.index(self.numerator), self.inputs.index(self.denominator)
        out = []
        for d in range(FIRST_REAL_BIN, self.top_bin + 1):
            n = d + k
            if not FIRST_REAL_BIN <= n <= self.top_bin:
                continue
            key = [0] * len(self.inputs)
            key[num_pos], key[den_pos] = n, d
            if self.slice_channel is not None:
                key[self.inputs.index(self.slice_channel)] = self.slice_bin
            key = tuple(key) if len(key) > 1 else key[0]
            folds, sizes, complete = [], [], True
            for pair in self.pairs.itertuples():
                e_grid, c_grid = self.grids[pair.experiment_sample_id], self.grids[pair.control_sample_id]
                if key not in e_grid.index or key not in c_grid.index:
                    complete = False
                    break
                e, c = e_grid.loc[key], c_grid.loc[key]
                if e["resp"] <= 0 or c["resp"] <= 0:      # no defined ratio
                    complete = False
                    break
                er, cr = float(e["resp"]), float(c["resp"])
                if self.detection_sd is not None:
                    # raise each response to its detection limit, so a denominator
                    # sitting at background cannot inflate the ratio
                    er = max(er, self.detection_multiplier * self.detection_sd / np.sqrt(e["size"]))
                    cr = max(cr, self.detection_multiplier * self.detection_sd / np.sqrt(c["size"]))
                folds.append(cr / er if pair.direction == "suppression" else er / cr)
                sizes += [int(e["size"]), int(c["size"])]
            if not complete or not folds:
                continue
            fcs = np.asarray(folds, float)
            logs = np.log(fcs)
            out.append({
                "k": k, "numerator_bin": n, "denominator_bin": d,
                "per_replicate": fcs,
                "fold_change": float(np.exp(logs.mean())),
                # SD of natural-log fold change across replicates; 0 for one replicate
                "cv": float(np.std(logs, ddof=1)) if len(fcs) > 1 else 0.0,
                "se_log": float(np.std(logs, ddof=1) / np.sqrt(len(fcs))) if len(fcs) > 1 else 0.0,
                "depth": int(min(sizes)),
            })
        self.cache[k] = out
        return out

    def peak(self, k: int, min_depth: int = 0, max_cv: float | None = None) -> dict | None:
        """Best bin on diagonal k. Pass max_cv when SEARCHING for an optimum, so a
        noisy thin bin cannot win; leave it None when reading a ratio chosen
        elsewhere, where the spread is a result rather than a disqualification."""
        candidates = [b for b in self.bins_on(k) if b["depth"] >= min_depth
                      and (max_cv is None or b["cv"] <= max_cv)]
        return max(candidates, key=lambda b: b["fold_change"]) if candidates else None

    def profile(self, min_depth: int = 0) -> pd.DataFrame:
        """One row per diagonal: its best bin (no spread guard) and how many bins
        it offered. Read `bins_eligible` beside the value: a diagonal offering one
        or two bins is a corner of the grid, not a measurement of a ratio."""
        rows = []
        for k in self.diagonals():
            eligible = [b for b in self.bins_on(k) if b["depth"] >= min_depth]
            best = max(eligible, key=lambda b: b["fold_change"]) if eligible else None
            rows.append({
                "system": self.name, "slice": self.slice_label, "k": k,
                "ratio_raw": self.raw(k), "ratio_label_raw": ratio_label(self.raw(k)),
                "ratio_molar": self.molar(k), "ratio_label_molar": ratio_label(self.molar(k)),
                "bins_eligible": len(eligible),
                "fold_change": best["fold_change"] if best else np.nan,
                "median_on_diagonal": float(np.median([b["fold_change"] for b in eligible])) if eligible else np.nan,
                "cv": best["cv"] if best else np.nan,
                "depth": best["depth"] if best else 0,
                "numerator_bin": best["numerator_bin"] if best else np.nan,
                "denominator_bin": best["denominator_bin"] if best else np.nan,
            })
        return pd.DataFrame(rows)

    def optimum(self, min_depth: int, max_cv: float | None) -> dict | None:
        """The diagonal whose best bin is largest, with the spread guard on.
        `at_edge` is True when it is the first or last diagonal that offered any
        eligible bin: the window did not contain the peak, so it is not an optimum."""
        best = None
        offered = []
        for k in self.diagonals():
            if any(b["depth"] >= min_depth for b in self.bins_on(k)):
                offered.append(k)
            b = self.peak(k, min_depth, max_cv)
            if b and (best is None or b["fold_change"] > best["fold_change"]):
                best = b
        if best is None:
            return None
        return {**best, "at_edge": bool(offered) and best["k"] in (min(offered), max(offered))}


def _samples(root: Path) -> pd.DataFrame:
    return pd.read_csv(root / "metadata" / "samples.csv", dtype=str)


def _find_sample(root: Path, suffix: str) -> str:
    ids = [s for s in _samples(root).sample_id if s.endswith(suffix)]
    if len(ids) != 1:
        raise SystemExit(f"{root.name}: expected one sample id ending in {suffix!r}, found {ids}. "
                         "Set 'untransfected' / 'control' in the config to the right suffix.")
    return ids[0]


def load_system(root, contrast_group: str, numerator: str, denominator: str, *,
                name: str | None = None, edge_count: int | None = None,
                max_decade: float | None = None, direction: str | None = None,
                detection_limit: float | None = None, untransfected: str = "controls_ntf",
                offset: float = 0.0, slice_channel: str | None = None,
                slice_bin: int | None = None,
                slice_edge_count: int | None = None) -> System:
    """Bin one contrast group of a finished run.

    edge_count  None uses the run's own grid; 17 over 10^3-10^7 is 0.25 decade.
    max_decade  ignore bins whose upper edge is above 10^this (None = whole grid).
    direction   None reads each pair's effect_direction from comparisons.csv.
    detection_limit  None for no censoring, or k to raise every response to
                k * SD(untransfected response) / sqrt(events in the bin).
    offset      two-colour offset c; 0 keeps raw intensity ratios.
    slice_channel, slice_bin, slice_edge_count
                three-marker runs only: hold the third marker at one bin of its own
                (usually coarser) grid. See slice_levels() for the levels.
    """
    root = Path(root).expanduser()
    plan = yaml.safe_load((root / "metadata" / "experiment.yaml").read_text())
    binning = plan.get("binning", {})
    lo = float(binning.get("linear_edge_log10_minimum", 3))
    hi = float(binning.get("linear_edge_log10_maximum", 7))
    edge_count = int(edge_count or binning.get("edge_count", 9))
    inputs = list(plan["panel"]["input_channels"])
    for channel in (numerator, denominator):
        if channel not in inputs:
            raise SystemExit(f"{root.name}: {channel!r} is not an input channel; inputs are {inputs}")
    if numerator == denominator:
        raise SystemExit("numerator and denominator must be different channels")
    third = [c for c in inputs if c not in (numerator, denominator)]
    if third and (slice_channel != third[0] or slice_bin is None):
        raise SystemExit(
            f"{root.name} has three input channels {inputs}. A ratio trajectory uses two, so "
            f"the third ({third[0]}) must be held at one level: pass slice_channel={third[0]!r} "
            "and a slice_bin from slice_levels(). Averaging over it would mix doses you did not "
            "choose to vary. For a DESIGNED co-transfection series use "
            "optional_cotransfection_ratio_scan/ instead.")
    if not third and slice_channel is not None:
        raise SystemExit(f"{root.name} has only two input channels; leave slice_channel None")

    comps = pd.read_csv(root / "metadata" / "comparisons.csv", dtype=str)
    if "resolution_status" in comps:
        comps = comps[comps.resolution_status.fillna("").str.strip().str.casefold() == "resolved"]
    pairs = comps[comps.contrast_group == contrast_group].copy()
    if pairs.empty:
        groups = sorted(comps.contrast_group.dropna().unique())
        raise SystemExit(f"{root.name}: no resolved comparisons in contrast group "
                         f"{contrast_group!r}; groups are {groups}")
    pairs["direction"] = [_direction(v, direction) for v in pairs.effect_direction]
    pairs = pairs.sort_values("biological_replicate").reset_index(drop=True)

    slice_decades = None
    if third:
        slice_count = int(slice_edge_count or edge_count)
        slice_width = (hi - lo) / (slice_count - 1)
        if not FIRST_REAL_BIN <= slice_bin <= slice_count:
            raise SystemExit(f"slice_bin {slice_bin} is outside {FIRST_REAL_BIN}-{slice_count} for "
                             f"{slice_count} edges (bin 1 is the underflow below 10^{lo:g})")
        low = lo + (slice_bin - FIRST_REAL_BIN) * slice_width
        slice_decades = (low, low + slice_width)
    grid = edge_count
    if third:
        grid = {numerator: edge_count, denominator: edge_count,
                third[0]: int(slice_edge_count or edge_count)}
    _, _, resp, _, _, binned = rb._setup(root, grid, (lo, hi))
    ids = sorted(set(pairs.experiment_sample_id) | set(pairs.control_sample_id))
    grids = {s: binned(s) for s in ids}

    width = (hi - lo) / (edge_count - 1)
    top = edge_count                     # last bin below the top edge
    if max_decade is not None:
        top = min(top, FIRST_REAL_BIN - 1 + int(np.floor((max_decade - lo) / width + 1e-9)))

    sd = None
    if detection_limit is not None:
        sid = _find_sample(root, untransfected)
        events = pd.read_parquet(root / "notebook_analysis" / "events" / "preprocessed" / f"{sid}.parquet",
                                 columns=[f"{resp}_comp"])
        sd = float(events[f"{resp}_comp"].std(ddof=1))

    return System(name=name or contrast_group, root=root, contrast_group=contrast_group,
                  numerator=numerator, denominator=denominator, response=resp,
                  pairs=pairs, grids=grids, inputs=inputs, edge_count=edge_count,
                  first_decade=lo, width=width, top_bin=top,
                  max_decade=max_decade if max_decade is not None else hi,
                  detection_sd=sd, detection_multiplier=detection_limit, offset=offset,
                  slice_channel=third[0] if third else None, slice_bin=slice_bin,
                  slice_decades=slice_decades)


def slice_levels(root, contrast_group: str, slice_channel: str, *,
                 edge_count: int | None = None) -> pd.DataFrame:
    """Events at each level of the held marker, summed over the group's samples.
    Bin 1 is the underflow catch-all (below the first edge) and is not a dose."""
    root = Path(root).expanduser()
    plan = yaml.safe_load((root / "metadata" / "experiment.yaml").read_text())
    binning = plan.get("binning", {})
    lo = float(binning.get("linear_edge_log10_minimum", 3))
    hi = float(binning.get("linear_edge_log10_maximum", 7))
    edge_count = int(edge_count or binning.get("edge_count", 9))
    comps = pd.read_csv(root / "metadata" / "comparisons.csv", dtype=str)
    if "resolution_status" in comps:
        comps = comps[comps.resolution_status.fillna("").str.strip().str.casefold() == "resolved"]
    rows = comps[comps.contrast_group == contrast_group]
    ids = sorted(set(rows.experiment_sample_id) | set(rows.control_sample_id))
    _, _, _, _, _, binned = rb._setup(root, edge_count, (lo, hi), channels=[slice_channel])
    counts = sum(binned(s)["size"] for s in ids)
    width = (hi - lo) / (edge_count - 1)
    return pd.DataFrame({
        "slice_bin": counts.index.astype(int),
        "decades": [("underflow" if b < FIRST_REAL_BIN else
                     f"{lo + (b - 2) * width:.2f}-{lo + (b - 1) * width:.2f}") for b in counts.index],
        "events_all_samples": counts.to_numpy(int)})


def describe_run(root) -> None:
    """Print what you need to fill in a config or notebook 05: channels, grid,
    contrast groups (replicates, direction) and the controls. Loads no events."""
    root = Path(root).expanduser()
    plan = yaml.safe_load((root / "metadata" / "experiment.yaml").read_text())
    binning = plan.get("binning", {})
    lo = float(binning.get("linear_edge_log10_minimum", 3))
    hi = float(binning.get("linear_edge_log10_maximum", 7))
    edges = int(binning.get("edge_count", 9))
    print(root)
    print(f"\ninput channels   {plan['panel']['input_channels']}")
    print(f"response channel {plan['panel']['response_channel']}")
    print(f"bin grid         10^{lo:g}-10^{hi:g}, {edges} edges = {(hi - lo) / (edges - 1):g}-decade bins")
    comps = pd.read_csv(root / "metadata" / "comparisons.csv", dtype=str)
    status = comps.get("resolution_status", pd.Series("resolved", index=comps.index))
    resolved = comps[status.fillna("").str.strip().str.casefold() == "resolved"]
    print("\ncontrast groups  (CONTRAST_GROUP / contrast_group)")
    for group, rows in resolved.groupby("contrast_group"):
        print(f"  {group:32s} {len(rows)} replicate pair(s) {list(rows.biological_replicate)}  "
              f"{', '.join(sorted(rows.effect_direction.str.casefold().unique()))}")
    skipped = len(comps) - len(resolved)
    if skipped:
        print(f"  ({skipped} unresolved comparison row(s) skipped)")
    controls_file = root / "metadata" / "controls.csv"
    if controls_file.exists():
        controls = pd.read_csv(controls_file, dtype=str)
        kind = controls.control_type.fillna("").str.strip().str.casefold()
        print("\ncontrols  (pass a sample-id SUFFIX, e.g. the part after '__')")
        for label, want in (("two-colour (calibration)", "two color control"),
                            ("negative / untransfected", "negative control")):
            ids = list(controls.sample_id[kind == want])
            print(f"  {label:26s} {ids if ids else 'none'}")
    events = root / "notebook_analysis" / "events" / "preprocessed"
    n = len(list(events.glob("*.parquet"))) if events.exists() else 0
    print(f"\npreprocessed event files: {n}" + ("" if n else "  -- run notebook 02 first"))
