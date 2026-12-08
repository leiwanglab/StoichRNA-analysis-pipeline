"""Run the co-transfection ratio scan on a finished Notebook 02 analysis.

`cytoflow_cotransfection.run_cotransfection_analysis` is the analysis behind the
NOR and NAND gate work. It is written as a stage *inside* the four-colour core
workflow, so it expects objects that only exist in that notebook's memory: the
fitted logicle scales, their tick arrays, and a control table in the beginner
workflow's column names.

This module supplies those from what a finished 0.5.0 run already saved, so the
scan can be run afterwards, from a run directory alone, without re-gating:

    saved by the main workflow            ->  what the scan expects
    ---------------------------------------------------------------
    notebook_analysis/gating/
        logicle_parameters.json           ->  logicle_scales
                                          ->  raw_ticks_by_channel
                                          ->  raw_tick_positions_by_channel
    notebook_analysis/clean_data/         ->  clean_data_path
    metadata/controls.csv + samples.csv   ->  control_metadata
    metadata/comparisons.csv              ->  sample metadata CSV
    metadata/experiment.yaml              ->  reference_bin_edges_linear

Nothing is refitted. The logicle transforms are read back from the parameters the
main analysis fitted and saved, so the slices land on the same scale the gating and
the heatmaps used.

What you still have to supply is the part that is not in the data: the **ratio design
table**, one row per designed ratio, with a label and a positive multiplier. That is
what makes this analysis different from trajectory sampling — the ratios here are the
ones you dialled in at transfection, not ones discovered in a stochastic spread. See
`ratio_scan_template.xlsx` and the README.

Usage:
    python cotransfection_from_run.py RUN_DIR --x APC-A750-A --y FITC-A --z PB450-A \
        --response ECD-A --ratios ratio_scan.xlsx --output scan_out
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from contextlib import contextmanager
from pathlib import Path

from matplotlib.figure import Figure

import numpy as np
import pandas as pd

# The release extracts its embedded source on import; the co-transfection stage and
# the logicle helpers both come from that snapshot, so this runs the same code the
# four-colour workflow runs.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import cytoflow_analysis_functions  # noqa: F401,E402
from cleaned_analysis.cytoflow_analysis_functions import (  # noqa: E402
    FittedLogicleScale,
    make_adaptive_logicle_raw_ticks,
)
from cleaned_analysis.cytoflow_cotransfection import (  # noqa: E402
    run_cotransfection_analysis,
)

TICK_KWARGS = {"linear_width": None, "n_linear_ticks": 5, "min_logicle_spacing": 0.06}


@contextmanager
def tolerate_tight_layout():
    """Survive an upstream matplotlib incompatibility in the co-transfection stage.

    `_plot_retention_heatmap` in cytoflow_cotransfection calls `fig.tight_layout()`
    on a figure that already has a colorbar. Matplotlib allowed that once; since 3.6
    it raises

        RuntimeError: Colorbar layout of new layout engine not compatible with old
        engine, and a colorbar has been created. Engine not changed.

    `environment.yml` does not pin matplotlib, so a fresh install hits this and the
    whole scan dies on a QC figure. The function is inside the release's embedded,
    checksum-verified source, so it cannot be fixed here.

    This makes that one call a no-op and lets the scan finish. The only consequence
    is slightly looser spacing on the retention-heatmap QC figure. Any other
    RuntimeError still propagates, and the patch is undone on exit. Remove this once
    the stage is fixed upstream or matplotlib is pinned below 3.6.
    """
    original = Figure.tight_layout

    def patched(self, *args, **kwargs):
        try:
            return original(self, *args, **kwargs)
        except RuntimeError as error:
            if "Colorbar layout" not in str(error):
                raise
            warnings.warn("skipped tight_layout on a figure with a colorbar "
                          "(upstream matplotlib incompatibility); see "
                          "tolerate_tight_layout", RuntimeWarning, stacklevel=2)

    Figure.tight_layout = patched
    try:
        yield
    finally:
        Figure.tight_layout = original


def logicle_context(run_dir, channels=None):
    """Rebuild (scales, raw ticks, tick positions) from the saved parameters.

    The main analysis fits the logicle once and writes T, W, M, A and r per channel.
    Reading them back gives the identical transform; the ticks are then derived with
    the same adaptive helper the core workflow uses, so axes match its figures.
    """
    run_dir = Path(run_dir)
    path = run_dir / "notebook_analysis" / "gating" / "logicle_parameters.json"
    if not path.exists():
        raise SystemExit(f"{path} not found. Run Notebook 02 on this experiment first; "
                         "the scan needs the logicle the main analysis fitted, and "
                         "refitting it here would not be the same transform.")
    saved = {entry["channel"]: entry for entry in json.loads(path.read_text())}
    wanted = list(channels) if channels else list(saved)
    missing = [c for c in wanted if c not in saved]
    if missing:
        raise SystemExit(f"no saved logicle for {missing}; have {sorted(saved)}")

    scales, ticks, positions = {}, {}, {}
    for channel in wanted:
        spec = saved[channel]
        scale = FittedLogicleScale(**{k: spec[k] for k in ("T", "W", "M", "A", "r")})
        scales[channel] = scale
        ticks[channel] = make_adaptive_logicle_raw_ticks(scale, **TICK_KWARGS)
        positions[channel] = scale.transform(ticks[channel])
    return scales, ticks, positions


def control_table(run_dir) -> pd.DataFrame:
    """metadata/controls.csv in the column names the scan expects.

    0.5.0 records the same facts under different names: `control_type` for `type`,
    and `source_channel` / `paired_channel` for the two colours of a two-colour
    control. Both `file_name` and `sample_name` come from samples.csv, because the
    clean-data workbooks are named after the FCS file on disk rather than the sample
    id -- a tube whose sample id is `exp_..__controls_tube6` is stored as
    `Tube6_clean_data.xlsx`.
    """
    run_dir = Path(run_dir)
    controls = pd.read_csv(run_dir / "metadata" / "controls.csv")
    samples = pd.read_csv(run_dir / "metadata" / "samples.csv").set_index("sample_id")
    files = [samples.loc[s, "fcs_file"] for s in controls.sample_id]
    table = pd.DataFrame({
        "file_name": files,
        # The scan opens "<sample_name>_clean_data.xlsx", and Notebook 02 names those
        # workbooks after the FCS file on disk, not the sample id -- so sample_name
        # here is the file stem ("Tube6"), matching the beginner workflow's table.
        "sample_name": [Path(str(f)).stem for f in files],
        "type": controls.control_type,
        "channel_x": controls.source_channel,
        "channel_y": controls.paired_channel,
    })
    if not table.type.eq("two color control").any():
        raise SystemExit(
            "this run declares no two-colour controls, so no ratio reference can be "
            "fitted. The scan needs a tube with both markers co-delivered 1:1 for "
            "each axis pair; add them to the Controls sheet and re-finalize metadata.")
    return table


def sample_metadata_csv(run_dir, destination) -> Path:
    """comparisons.csv as the experiment/control CSV the scan reads.

    The scan resolves clean-data workbooks by file stem, so the sample ids are
    translated to their FCS file names here.
    """
    run_dir = Path(run_dir)
    comparisons = pd.read_csv(run_dir / "metadata" / "comparisons.csv")
    samples = pd.read_csv(run_dir / "metadata" / "samples.csv").set_index("sample_id")
    stem = lambda sid: Path(samples.loc[sid, "fcs_file"]).stem  # noqa: E731
    table = pd.DataFrame({
        "sample_name": comparisons.contrast_group.astype(str) + "_rep"
                       + comparisons.biological_replicate.astype(str),
        "experiment": [stem(s) for s in comparisons.experiment_sample_id],
        "control": [stem(s) for s in comparisons.control_sample_id],
        "MOA": comparisons.get("effect_direction", "suppression"),
    })
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(destination, index=False)
    return destination


def reference_bin_edges(run_dir, edge_count=None) -> np.ndarray:
    """The run's own binning grid, as linear edges spanning 10^3 to 10^7."""
    if edge_count is None:
        import yaml
        plan = Path(run_dir) / "metadata" / "experiment.yaml"
        settings = yaml.safe_load(plan.read_text()) if plan.exists() else {}
        edge_count = (settings.get("analysis", {}) or {}).get("edge_count", 9)
    return np.power(10.0, np.linspace(3, 7, int(edge_count)))


def run_from_finished_run(run_dir, *, axis_channels, ratio_files, response_channel,
                          output, base_multipliers=None, edge_count=None,
                          sample_names=None, **kwargs):
    """Adapt a finished run and hand it to run_cotransfection_analysis.

    `axis_channels` is {'x': ..., 'y': ..., 'z': ...}; x is the reference axis and
    y and z carry the designed ratio multipliers. `ratio_files` is {'y': path,
    'z': path} -- the same file twice is normal when both axes share a design.
    """
    run_dir, output = Path(run_dir), Path(output)
    output.mkdir(parents=True, exist_ok=True)
    channels = [*axis_channels.values(), response_channel]
    scales, ticks, positions = logicle_context(run_dir, channels)

    with tolerate_tight_layout():
        return run_cotransfection_analysis(
            control_metadata=control_table(run_dir),
            clean_data_path=run_dir / "notebook_analysis" / "clean_data",
            output_folder=output,
            ratio_files_by_axis={k: Path(v) for k, v in ratio_files.items()},
            axis_channel_map=axis_channels,
            base_multipliers=base_multipliers or {"x": 1.0, "y": 1.0, "z": 1.0},
            logicle_scales=scales,
            raw_ticks_by_channel=ticks,
            raw_tick_positions_by_channel=positions,
            response_channel=response_channel,
            reference_bin_edges_linear=reference_bin_edges(run_dir, edge_count),
            sample_names=sample_names,
            sample_metadata_file=sample_metadata_csv(
                run_dir, output / "sample_metadata_from_run.csv"),
            **kwargs)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("run_dir")
    parser.add_argument("--x", required=True, help="reference axis channel")
    parser.add_argument("--y", required=True, help="first ratio axis")
    parser.add_argument("--z", required=True, help="second ratio axis")
    parser.add_argument("--response", required=True, help="output channel")
    parser.add_argument("--ratios", required=True,
                        help="ratio design table; see ratio_scan_template.xlsx")
    parser.add_argument("--ratios-z", default=None,
                        help="a different design table for z; defaults to --ratios")
    parser.add_argument("--output", default="cotransfection_scan")
    parser.add_argument("--edge-count", type=int, default=None)
    parser.add_argument("--tube-radius", type=float, default=0.05,
                        help="half-width of the slice around each design's line")
    parser.add_argument("--min-bin-count", type=int, default=10)
    parser.add_argument("--no-fold-change", action="store_true")
    parser.add_argument("--plot-all-designs", action="store_true")
    args = parser.parse_args()

    result = run_from_finished_run(
        args.run_dir,
        axis_channels={"x": args.x, "y": args.y, "z": args.z},
        ratio_files={"y": args.ratios, "z": args.ratios_z or args.ratios},
        response_channel=args.response,
        output=args.output,
        edge_count=args.edge_count,
        tube_radius=args.tube_radius,
        min_bin_count=args.min_bin_count,
        calculate_fold_change=not args.no_fold_change,
        qc_sample_names=[],
        qc_plot_all_designs=args.plot_all_designs,
    )
    print(f"wrote {result['output_folder']}")


if __name__ == "__main__":
    main()
