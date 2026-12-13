"""Run the co-transfection ratio scan on a finished Notebook 02 analysis.

This does on a finished run exactly what the main workflow's co-transfection stage
does when `cotransfection.enabled` is true, without re-gating:

1. slice every sample along each designed ratio line
   (`cytoflow_cotransfection.run_cotransfection_analysis`, fold change OFF), then
2. infer each ratio-bin effect across paired BIOLOGICAL replicates
   (`cytoflow_pipeline.slicing.compute_cotransfection_replicate_inference`): one
   paired log2 contrast per replicate pair and bin, a t test across replicates,
   Benjamini-Hochberg within each contrast group, bootstrap intervals. Events are
   never treated as replicates.

Everything that describes the run is read from it with the pipeline's own loaders:
the bin grid, event floor, statistics settings and seeds (`experiment.yaml`), the
resolved comparisons and samples, the controls (control types matched in any case),
and the fitted logicle of every channel.

What you supply is the design:
* `axis_channels` {'x', 'y', 'z'}: x is the reference axis; y and z carry the designed
  ratio multipliers;
* `ratio_files` {'y', 'z'}: the design tables (see ratio_scan_template.xlsx);
* optionally `base_multipliers`, `tube_radius`, `curve_points`.
If the run's own `cotransfection` block is enabled, its values are the defaults and
anything you pass overrides them. If it is disabled, its contents are form defaults
nobody chose, so they are ignored: axis channels and ratio files are then required
and the base multipliers default to 1:1:1.

Usage:
    python cotransfection_from_run.py RUN_DIR --x ECD-A --y PB450-A --z APC-A750-A \
        --ratios RUN_DIR/ratio_scan.xlsx --output scan_out
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

# The release extracts its embedded source on import; everything below comes from
# that snapshot, so this runs the same code the main workflow runs.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import cytoflow_analysis_functions  # noqa: F401,E402
from cleaned_analysis.cytoflow_analysis_functions import (  # noqa: E402
    FittedLogicleScale,
    make_adaptive_logicle_raw_ticks,
)
from cleaned_analysis.cytoflow_cotransfection import (  # noqa: E402
    run_cotransfection_analysis,
)
from cytoflow_pipeline.config import load_experiment_config  # noqa: E402
from cytoflow_pipeline.metadata import load_metadata  # noqa: E402
from cytoflow_pipeline.reporting import (  # noqa: E402
    save_replicate_heatmaps,
    write_replicate_inference_html,
    write_replicate_inference_workbook,
)
from cytoflow_pipeline.slicing import (  # noqa: E402
    compute_cotransfection_replicate_inference,
)

TICK_KWARGS = {"linear_width": None, "n_linear_ticks": 5, "min_logicle_spacing": 0.06}


@contextmanager
def tolerate_tight_layout():
    """Survive one known failure inside the co-transfection stage's QC plotting.

    Importing cytoflow sets matplotlib's `figure.constrained_layout.use` to True for
    the whole session. `_plot_retention_heatmap` then calls `fig.tight_layout()` on a
    constrained-layout figure that already has a colorbar, and matplotlib refuses:

        RuntimeError: Colorbar layout of new layout engine not compatible with old
        engine, and a colorbar has been created. Engine not changed.

    The main workflow would hit the same error with co-transfection enabled. While
    this context is active, a RuntimeError with that message is turned into a warning
    (the figure simply keeps its constrained layout); every other error propagates,
    and Figure.tight_layout is restored on exit.
    """
    original = Figure.tight_layout

    def patched(self, *args, **kwargs):
        try:
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message="The figure layout has changed to tight")
                return original(self, *args, **kwargs)
        except RuntimeError as error:
            if "Colorbar layout" not in str(error):
                raise
            warnings.warn("kept constrained layout on a retention heatmap "
                          "(tight_layout refused a figure with a colorbar)",
                          RuntimeWarning, stacklevel=2)

    Figure.tight_layout = patched
    try:
        yield
    finally:
        Figure.tight_layout = original


# --------------------------------------------------------------------------- run
def load_run(run_dir):
    """The run's validated config and metadata, via the pipeline's own loaders."""
    run_dir = Path(run_dir).expanduser().resolve()
    plan = run_dir / "metadata" / "experiment.yaml"
    if not plan.exists():
        raise SystemExit(f"{plan} not found: finalize the metadata and run Notebook 02 first")
    config = load_experiment_config(plan, environment={"CYTOFLOW_DATA_ROOT": str(run_dir)})
    metadata = load_metadata(config, check_data_files=False)
    return run_dir, config, metadata


def logicle_context(run_dir, channels=None):
    """Rebuild (scales, raw ticks, tick positions) from the saved logicle parameters.

    Nothing is refitted: T, W, M, A and r are read back from what Notebook 02 fitted,
    and the ticks come from the same adaptive helper the core workflow uses.
    """
    path = Path(run_dir) / "notebook_analysis" / "gating" / "logicle_parameters.json"
    if not path.exists():
        raise SystemExit(f"{path} not found. Run Notebook 02 on this experiment first; "
                         "the scan needs the logicle the main analysis fitted.")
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


def control_table(config, metadata) -> pd.DataFrame:
    """The control table the scan expects, built exactly as the main workflow builds
    it (control types are already lower-cased by the config loader)."""
    rows = []
    for control in config.controls:
        sample = metadata.sample(control["sample_id"])
        rows.append({
            "sample_id": sample["sample_id"],
            "file_name": sample["fcs_file"],
            "file_path": str(config.experiment_root / sample["fcs_file"]),
            "sample_name": Path(sample["fcs_file"]).stem,
            "type": control["control_type"],
            "channel_x": control.get("source_channel"),
            "channel_y": control.get("paired_channel"),
        })
    return pd.DataFrame(rows)


def check_two_colour_coverage(controls: pd.DataFrame, axis_channels: dict) -> pd.DataFrame:
    """The design lines need a two-colour control linking x with y and x with z
    (either order). Fail now, with the fix, rather than after the slicing."""
    pairs = controls[controls.type == "two color control"]
    have = {frozenset((a, b)) for a, b in zip(pairs.channel_x, pairs.channel_y)}
    x = axis_channels["x"]
    missing = [axis for axis in ("y", "z")
               if frozenset((x, axis_channels[axis])) not in have]
    if missing:
        need = ", ".join(f"{x} + {axis_channels[a]}" for a in missing)
        raise SystemExit(
            f"no two-colour control for {need}. The scan fits each design line from a "
            "1:1 control linking the reference axis (x) with each ratio axis. Declared "
            f"two-colour controls: {sorted(tuple(sorted(p)) for p in have) or 'none'}. Add "
            "them on the Controls sheet and re-finalize, or choose a different x.")
    return pairs


def scan_settings(run_dir, config, *, axis_channels=None, ratio_files=None,
                  base_multipliers=None, tube_radius=None, curve_points=None) -> dict:
    """The design, from arguments first and the run's enabled cotransfection block second."""
    block = config.cotransfection if config.cotransfection.get("enabled") else {}
    axis = axis_channels or block.get("axisChannels")
    files = ratio_files or block.get("ratioFiles")
    if not axis or not all(axis.get(k) for k in ("x", "y", "z")):
        raise SystemExit("axis channels are required ({'x': ..., 'y': ..., 'z': ...}); "
                         "this run's cotransfection block is not enabled")
    if not files or not all(files.get(k) for k in ("y", "z")):
        raise SystemExit("ratio files are required ({'y': path, 'z': path})")
    inputs = list(config.input_channels)
    bad = [c for c in axis.values() if c not in inputs]
    if bad or len(set(axis.values())) != 3:
        raise SystemExit(f"axis channels {axis} must be three different input channels "
                         f"of this run: {inputs}")
    resolved_files = {}
    for k, value in files.items():
        p = Path(str(value)).expanduser()
        p = p if p.is_absolute() else (run_dir / p)
        if not p.exists():
            hint = ""
            if (run_dir / p.name).exists() and p.parent != run_dir:
                hint = (f"\nA file with that name is in the run folder: {run_dir / p.name}"
                        f"\nIn the notebook use RUN_DIR / '{p.name}' (MODULE is the release's "
                        "co-transfection folder, which holds only the template).")
            raise SystemExit(f"ratio file for {k} not found: {p}{hint}")
        resolved_files[k] = p.resolve()
    multipliers = base_multipliers or block.get("baseMultipliers") or {"x": 1.0, "y": 1.0, "z": 1.0}
    return {
        "axis_channels": {k: axis[k] for k in ("x", "y", "z")},
        "ratio_files": resolved_files,
        "base_multipliers": {k: float(multipliers[k]) for k in ("x", "y", "z")},
        "tube_radius": float(tube_radius if tube_radius is not None else block.get("tubeRadius", 0.05)),
        "curve_points": int(curve_points if curve_points is not None else block.get("curvePoints", 1000)),
        "source": "arguments" if axis_channels or not block else "run cotransfection block",
    }


def reference_bin_edges(config, edge_count=None) -> np.ndarray:
    """The run's own reference-axis grid as linear edges, as the workflow builds it."""
    binning = config.binning
    lo = float(binning["linear_edge_log10_minimum"])
    hi = float(binning["linear_edge_log10_maximum"])
    return np.power(10.0, np.linspace(lo, hi, int(edge_count or binning["edge_count"])))


def sample_names(run_dir, metadata) -> dict:
    """{sample_id: clean-table name} for every sample in a resolved comparison.
    Notebook 02 names clean-data workbooks after the FCS file stem."""
    names = {}
    for comparison in metadata.resolved_comparisons:
        for sid in (comparison["experiment_sample_id"], comparison["control_sample_id"]):
            names[sid] = Path(metadata.sample(sid)["fcs_file"]).stem
    by_name = {}
    for sid, name in names.items():
        by_name.setdefault(name, []).append(sid)
    clashes = {n: ids for n, ids in by_name.items() if len(ids) > 1}
    if clashes:
        raise SystemExit(f"different samples share one FCS file name, so their clean-data "
                         f"workbooks overwrite each other: {clashes}. Rename the FCS files.")
    clean = Path(run_dir) / "notebook_analysis" / "clean_data"
    missing = [n for n in names.values() if not (clean / f"{n}_clean_data.xlsx").exists()]
    if missing:
        raise SystemExit(f"no clean-data workbook in {clean} for {missing}; were these "
                         "samples included in Notebook 02?")
    return names


def run_from_finished_run(run_dir, *, output, axis_channels=None, ratio_files=None,
                          base_multipliers=None, tube_radius=None, curve_points=None,
                          edge_count=None, plot_all_designs=False, replace_output=False):
    """Slice a finished run along each designed ratio and infer across replicates.

    Returns a dict with the output folder, the settings used, the ratio designs and
    the replicate inference result.
    """
    run_dir, config, metadata = load_run(run_dir)
    output = Path(output).expanduser().resolve()
    if output.exists() and any(output.iterdir()) and not replace_output:
        raise SystemExit(f"{output} is not empty. Choose a new folder, or set "
                         "replace_output=True (--replace-output) to write over it (stale figures from an "
                         "earlier design would otherwise stay mixed in).")
    output.mkdir(parents=True, exist_ok=True)
    if not metadata.resolved_comparisons:
        raise SystemExit("this run has no resolved comparisons to score")

    settings = scan_settings(run_dir, config, axis_channels=axis_channels,
                             ratio_files=ratio_files, base_multipliers=base_multipliers,
                             tube_radius=tube_radius, curve_points=curve_points)
    controls = control_table(config, metadata)
    check_two_colour_coverage(controls, settings["axis_channels"])
    scales, ticks, positions = logicle_context(run_dir)
    names = sample_names(run_dir, metadata)
    response = config.response_channel
    minimum_count = int(config.binning["minimum_event_count"])
    edges = reference_bin_edges(config, edge_count)

    with tolerate_tight_layout():
        result = run_cotransfection_analysis(
            control_metadata=controls,
            clean_data_path=run_dir / "notebook_analysis" / "clean_data",
            output_folder=output,
            ratio_files_by_axis=settings["ratio_files"],
            axis_channel_map=settings["axis_channels"],
            base_multipliers=settings["base_multipliers"],
            logicle_scales=scales,
            raw_ticks_by_channel=ticks,
            raw_tick_positions_by_channel=positions,
            response_channel=response,
            reference_bin_edges_linear=edges,
            # The stage takes Path(name).stem of each name; a dummy suffix keeps file
            # names that contain a dot (e.g. "0.33x") intact.
            sample_names=[f"{n}.fcs" for n in sorted(set(names.values()))],
            tube_radius=settings["tube_radius"],
            curve_points=settings["curve_points"],
            min_bin_count=minimum_count,
            qc_sample_names=[],
            qc_plot_all_designs=plot_all_designs,
            calculate_fold_change=False,      # event-level tests are not inference
        )

    statistics = config.statistics
    inference = compute_cotransfection_replicate_inference(
        result["slice_statistics"], names, metadata.resolved_comparisons,
        metadata.samples_by_id,
        response_column=f"{response}_comp_logicle",
        response_scale=scales[response],
        minimum_event_count=minimum_count,
        minimum_biological_replicates=int(statistics["minimum_biological_replicates"]),
        bootstrap_iterations=int(statistics["bootstrap_iterations"]),
        confidence_level=float(statistics["confidence_level"]),
        fdr_alpha=float(statistics["fdr_alpha"]),
        random_seed=config.random_seeds["bootstrap"],
    )

    designs = result["ratio_designs"]
    y_labels = {int(r.y_index): str(r.y_label) for r in
                designs[["y_index", "y_label"]].drop_duplicates().itertuples(index=False)}
    z_labels = {int(r.z_index): str(r.z_label) for r in
                designs[["z_index", "z_label"]].drop_duplicates().itertuples(index=False)}

    def label_ratio_bins(table):
        if "bin_3d" not in table.columns:
            return table
        labeled = table.copy()
        parts = labeled["bin_3d"].map(
            lambda v: tuple(v) if isinstance(v, (list, tuple, np.ndarray)) and len(v) == 3
            else (None, None, None))
        labeled["y_ratio_index"] = parts.map(lambda v: v[0])
        labeled["z_ratio_index"] = parts.map(lambda v: v[1])
        labeled["reference_expression_bin"] = parts.map(lambda v: v[2])
        labeled["y_ratio_label"] = labeled["y_ratio_index"].map(y_labels)
        labeled["z_ratio_label"] = labeled["z_ratio_index"].map(z_labels)
        return labeled

    inference = replace(
        inference,
        sample_response_summaries=label_ratio_bins(inference.sample_response_summaries),
        replicate_observations=label_ratio_bins(inference.replicate_observations),
        inferential_results=label_ratio_bins(inference.inferential_results),
        omitted_bins=label_ratio_bins(inference.omitted_bins),
    )
    write_replicate_inference_workbook(output / "cotransfection_replicate_inference.xlsx", inference)
    write_replicate_inference_html(output / "cotransfection_replicate_inference.html", inference)
    axes = settings["axis_channels"]
    save_replicate_heatmaps(
        output / "foldchange_by_biological_replicate",
        inference.replicate_observations,
        bin_id_column="bin_3d",
        input_channels=(axes["y"], axes["z"], axes["x"]),
        bin_labels_by_dimension={0: y_labels, 1: z_labels},
        inferential_results=inference.inferential_results,
        color_channel=response,
    )
    record = {
        "run": str(run_dir),
        **{k: (v if k != "ratio_files" else {a: str(p) for a, p in v.items()})
           for k, v in settings.items()},
        "response_channel": response,
        "reference_bin_edges_linear": [float(e) for e in edges],
        "minimum_event_count": minimum_count,
        "statistics": {k: statistics[k] for k in (
            "minimum_biological_replicates", "bootstrap_iterations",
            "confidence_level", "fdr_alpha")},
        "comparisons": len(metadata.resolved_comparisons),
        "inferential_unit": "biological_replicate_pair",
        "event_counts_are_inferential_replicates": False,
    }
    (output / "scan_settings.json").write_text(json.dumps(record, indent=2))
    return {"output_folder": output, "settings": record, "ratio_designs": designs,
            "inference": inference}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("run_dir")
    parser.add_argument("--x", help="reference axis channel")
    parser.add_argument("--y", help="first ratio axis")
    parser.add_argument("--z", help="second ratio axis")
    parser.add_argument("--ratios", help="ratio design table; see ratio_scan_template.xlsx")
    parser.add_argument("--ratios-z", default=None,
                        help="a different design table for z; defaults to --ratios")
    parser.add_argument("--base-multipliers", nargs=3, type=float, metavar=("X", "Y", "Z"),
                        default=None, help="design base multipliers; default 1 1 1")
    parser.add_argument("--output", required=True)
    parser.add_argument("--replace-output", action="store_true")
    parser.add_argument("--edge-count", type=int, default=None,
                        help="reference-axis bin edges; default: the run's own")
    parser.add_argument("--tube-radius", type=float, default=None,
                        help="half-width of the slice around each design's line (default 0.05)")
    parser.add_argument("--curve-points", type=int, default=None)
    parser.add_argument("--plot-all-designs", action="store_true")
    args = parser.parse_args()

    axis = ({"x": args.x, "y": args.y, "z": args.z}
            if any((args.x, args.y, args.z)) else None)
    files = ({"y": args.ratios, "z": args.ratios_z or args.ratios} if args.ratios else None)
    multipliers = (dict(zip("xyz", args.base_multipliers)) if args.base_multipliers else None)
    result = run_from_finished_run(
        args.run_dir, output=args.output, axis_channels=axis, ratio_files=files,
        base_multipliers=multipliers, tube_radius=args.tube_radius,
        curve_points=args.curve_points, edge_count=args.edge_count,
        plot_all_designs=args.plot_all_designs, replace_output=args.replace_output)
    groups = result["inference"].contrast_groups
    print(groups.to_string(index=False) if len(groups) else "no contrast groups")
    print(f"\nwrote {result['output_folder']}")


if __name__ == "__main__":
    main()
