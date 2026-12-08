"""The two-colour calibration offset: the intensity ratio at which two markers are equimolar.

A ratio read off the marker axes is an intensity ratio. It differs from the molar
ratio by however much detected signal each fluorophore gives per molecule, and that
difference is not separable from a difference in stoichiometry by looking at the
experiment alone. The offset c is measured from a control tube in which both markers
are co-delivered 1:1:

    log10(molar ratio num:den) = log10(intensity num / intensity den) - c

c is estimated by orthogonal distance regression of the two markers against each
other in logicle space, through the origin, after local-outlier-factor filtering and
density-equalised downsampling -- the same fit the main workflow uses for its own
two-colour controls (`process_two_color_controls`), called here through the portable
`cytoflow_analysis_functions` release so the number is identical.

`median_offset` returns an independent estimate, the median log10 intensity ratio of
the control's double-positive cells. The two agreed to within 0.014 decades on the
three systems in the manuscript, which is the check worth running before trusting a
new control tube.

When to apply c, and when not to, is a scientific choice and not a default:

  * Within one experiment, where each arm has its own chemistry-matched two-colour
    control, apply it. The arms are then on a common molar axis.
  * Between experiments, do not apply it. A control tube carries the same
    preparation variability as any other tube -- within a single experiment we
    measured 0.26 decades of marker-ratio difference between an experiment and its
    own control at identical chemistry and mix -- so a cross-experiment calibration
    adds noise rather than removing it. Report raw intensity ratios instead, which
    also lets a trajectory be traced directly on the rendered heatmap.

`--calibration-root` lets one run borrow another's control, for the case where two
runs must share one offset so the difference between them carries no calibration
component. The cost is that the absolute ratio then inherits the lending day's
channel balance.

Requires the clean-data workbook the main workflow writes at
``<run>/notebook_analysis/clean_data/<fcs stem>_clean_data.xlsx`` and the fitted
logicle parameters at ``<run>/notebook_analysis/gating/logicle_parameters.json``.

Usage:
    python two_colour_calibration.py RUN_DIR --numerator PB450-A --denominator APC-A750-A
    python two_colour_calibration.py RUN_DIR --numerator PB450-A --denominator APC-A750-A \
        --control controls_tube5 --median-check
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# The portable release extracts its internal source and puts it on sys.path on import;
# the calibration helpers then come from the same snapshot the main notebooks use.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import cytoflow_analysis_functions  # noqa: F401,E402
from cleaned_analysis.cytoflow_analysis_functions import (  # noqa: E402
    FittedLogicleScale,
    density_equalized_downsample,
    fit_model_with_odrpack,
    linear_model_wi_logicle,
    remove_outliers_lof,
)

DOWNSAMPLE_TARGET = 5000
LOF_NEIGHBOURS = 30
DENSITY_POWER = 1.0


def samples(run_dir) -> pd.DataFrame:
    return pd.read_csv(Path(run_dir) / "metadata" / "samples.csv").set_index("sample_id")


def sample_id(run_dir, suffix: str) -> str:
    """The one sample whose id ends in '__<suffix>'."""
    match = [s for s in samples(run_dir).index if s.endswith("__" + suffix)]
    if len(match) != 1:
        raise SystemExit(f"{Path(run_dir).name}: expected one sample ending in "
                         f"'{suffix}', got {match}")
    return match[0]


def logicle_scale(run_dir, channel: str) -> FittedLogicleScale:
    """The fitted logicle the main analysis used for one channel."""
    path = Path(run_dir) / "notebook_analysis" / "gating" / "logicle_parameters.json"
    spec = next(p for p in json.loads(path.read_text()) if p["channel"] == channel)
    return FittedLogicleScale(**{k: spec[k] for k in ("T", "W", "M", "A", "r")})


def clean_data(run_dir, control: str) -> pd.DataFrame:
    """The control tube's cleaned events, named after the FCS file on disk.

    The workbook is named from the file name, not the sample id: a tube whose FCS
    header says "Tube 4.fcs" while the sample is called tube5 is stored under the
    file's own stem.
    """
    run_dir = Path(run_dir)
    stem = Path(samples(run_dir).loc[sample_id(run_dir, control), "fcs_file"]).stem
    return pd.read_excel(run_dir / "notebook_analysis" / "clean_data"
                         / f"{stem}_clean_data.xlsx")


def equimolar_offset(run_dir, numerator: str, denominator: str, *,
                     control: str = "controls_tube5",
                     calibration_root=None) -> tuple[float, float]:
    """c and the fitted slope, from the 1:1 two-colour control.

    Fits denominator = slope * numerator through the origin by ODR in logicle space;
    c = -log10(slope) is the log10 intensity ratio numerator:denominator at which the
    two markers are equimolar.
    """
    root = Path(calibration_root or run_dir)
    frame = clean_data(root, control)
    x, y = f"{numerator}_comp_logicle", f"{denominator}_comp_logicle"
    xy = frame[[x, y]].dropna()
    filtered = remove_outliers_lof(xy)
    keep = min(DOWNSAMPLE_TARGET / filtered.shape[0], 0.5)
    down = density_equalized_downsample(filtered, keep_fraction=keep,
                                        n_neighbors=LOF_NEIGHBOURS,
                                        density_power=DENSITY_POWER)
    fit = fit_model_with_odrpack(
        x=down[x], y=down[y], model_func=linear_model_wi_logicle, beta0=[np.log(1.0)],
        logicle_scales_xy={"x": logicle_scale(root, numerator),
                           "y": logicle_scale(root, denominator)})
    slope = float(np.exp(np.asarray(fit["solution"].beta, dtype=float)[0]))
    return -float(np.log10(slope)), slope


def median_offset(run_dir, numerator: str, denominator: str, *,
                  control: str = "controls_tube5", multiplier: float = 10.0,
                  calibration_root=None) -> float:
    """Independent check: the median log10 intensity ratio of double-positive control cells.

    Positivity is `multiplier` times the untransfected control's 99.5th percentile on
    each channel, so the estimate is taken well clear of background.
    """
    root = Path(calibration_root or run_dir)
    untransfected = preprocessed(root, sample_id(root, "controls_ntf"))
    cut = {c: multiplier * float(np.percentile(untransfected[f"{c}_comp"], 99.5))
           for c in (numerator, denominator)}
    control_events = preprocessed(root, sample_id(root, control))
    keep = np.ones(len(control_events), dtype=bool)
    for channel, value in cut.items():
        keep &= control_events[f"{channel}_comp"].to_numpy() > value
    bright = control_events.loc[keep]
    return float(np.median(np.log10(bright[f"{numerator}_comp"])
                           - np.log10(bright[f"{denominator}_comp"])))


def preprocessed(run_dir, sid: str) -> pd.DataFrame:
    """One sample's compensated, gated events, as Notebook 02 wrote them."""
    return pd.read_parquet(Path(run_dir) / "notebook_analysis" / "events"
                           / "preprocessed" / f"{sid}.parquet")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("run_dir")
    parser.add_argument("--numerator", required=True,
                        help="channel on top of the ratio, e.g. PB450-A")
    parser.add_argument("--denominator", required=True,
                        help="channel underneath, e.g. APC-A750-A")
    parser.add_argument("--control", default="controls_tube5",
                        help="sample-id suffix of the 1:1 two-colour control")
    parser.add_argument("--calibration-root", default=None,
                        help="borrow another run's control tube")
    parser.add_argument("--median-check", action="store_true",
                        help="also report the independent median estimate")
    args = parser.parse_args()

    offset, slope = equimolar_offset(args.run_dir, args.numerator, args.denominator,
                                     control=args.control,
                                     calibration_root=args.calibration_root)
    print(f"{Path(args.run_dir).name}  {args.numerator}:{args.denominator}")
    print(f"  ODR slope          {slope:.4f}")
    print(f"  offset c           {offset:+.4f} decades")
    if args.median_check:
        median = median_offset(args.run_dir, args.numerator, args.denominator,
                               control=args.control,
                               calibration_root=args.calibration_root)
        print(f"  median estimate    {median:+.4f} decades "
              f"(difference {abs(median - offset):.4f})")
    print(f"\n  subtract c from log10({args.numerator}/{args.denominator}) to get the "
          f"molar ratio;\n  pass it to trajectory_sampling.py as --offset {offset:.4f}")


if __name__ == "__main__":
    main()
