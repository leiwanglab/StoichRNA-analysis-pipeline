"""Re-bin a finished Cytoflow pipeline run at a different edge_count, reading
its saved per-event parquet instead of re-running notebook 02.

    python rebin_finished_run.py <experiment_root> <edge_count> [floor]

<edge_count> is one number for every channel, or a per-channel spec such as
"APC-A750-A=17,PB450-A=9,ECD-A=17" to bin the panel-stack axis more coarsely
than the two plotted axes.

Reproduces the pipeline estimator exactly: bins the compensated linear values
on edges [0] + 10**linspace(3, 7, edge_count), takes the per-bin mean of the
logicle response, inverts the fitted logicle to get response_linear, forms
EXP/CTRL per biological replicate, averages in log2, then a one-sample t test
per bin and Benjamini-Hochberg across the contrast group.

Validated 2026-11-24 against the published 9/6 runs at edge_count 9 - exact
match on tested and FDR-rejected counts for all four contrast groups
(293T pseudoU 437/116, 293T UTP 381/186, iPSC pseudoU 62/26, iPSC UTP 47/35).

ONE NON-OBVIOUS PIPELINE BEHAVIOUR, and the reason a naive rebin disagrees:
events whose compensated value is NEGATIVE are folded into bin 1 rather than
dropped (np.clip(digitize(...), 1, None)). Without that clip, bin 1 is
undercounted and a few hundred spurious bins appear at index 0.

This recomputes locally; it does not write pipeline artifacts. To make a new
grid official, change edge_count in BOTH cytoflow_data_input_form.xlsx and
metadata/experiment.yaml, then re-run notebook 02.
"""
import json, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd, yaml
from scipy import stats
from cytoflow.utility.logicle_ext.Logicle import Logicle
warnings.filterwarnings("ignore")


def bh(p):
    p = np.asarray(p, float); n = len(p)
    o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def _setup(root, edge_count, dec, channels=None):
    """Shared binning machinery: returns the per-sample binner and its context.

    binned(sample_id) gives one row per occupied bin, indexed by __bin_<channel>,
    with "mean" (mean of the logicle response), "size" (events) and "resp"
    (that mean inverted back through the fitted logicle, i.e. linear response).
    """
    root = Path(root)
    cfg = yaml.safe_load((root / "metadata" / "experiment.yaml").read_text())
    inputs = cfg["panel"]["input_channels"]
    # `channels` MARGINALIZES an input axis away: binning on a subset re-groups
    # the per-event parquet, which is not the same as collapsing a finished
    # grid. The estimator takes a mean of the logicle response inside each bin,
    # so a mean-of-means over the dropped axis is weighted wrong, and the
    # floor is applied per bin - split across a third axis, bins fall under it
    # and are gone for good. Re-grouping the events applies the floor once, at
    # the resolution actually being reported.
    if channels is not None:
        missing = [c for c in channels if c not in inputs]
        if missing:
            raise ValueError(f"{missing} are not input channels of this run")
        inputs = list(channels)
    resp = cfg["panel"]["response_channel"]
    params = {d["channel"]: d for d in json.loads(
        (root / "notebook_analysis" / "gating" / "logicle_parameters.json").read_text())}
    pr = params[resp]
    lg = Logicle(pr["T"], pr["W"], pr["M"], pr["A"])

    if isinstance(edge_count, dict):
        edge_count = {c: n for c, n in edge_count.items() if c in inputs}
        missing = [c for c in inputs if c not in edge_count]
        if missing:
            raise ValueError(f"edge_count dict is missing {missing}")
        ecs = {c: int(edge_count[c]) for c in inputs}
    else:
        ecs = {c: int(edge_count) for c in inputs}
    edges = {c: np.concatenate(
        [[0.0], 10.0 ** np.linspace(dec[0], dec[1], ecs[c])]) for c in inputs}
    ev = root / "notebook_analysis" / "events" / "preprocessed"

    cache = {}
    def binned(sample_id):
        if sample_id in cache:
            return cache[sample_id]
        d = pd.read_parquet(ev / f"{sample_id}.parquet")
        for c in inputs:
            d[f"__bin_{c}"] = np.clip(
                np.digitize(d[f"{c}_comp"].to_numpy(), edges[c]), 1, None)
        bincols = [f"__bin_{c}" for c in inputs]
        g = d.groupby(bincols)[f"{resp}_comp_logicle"].agg(["mean", "size"])
        g["resp"] = [lg.inverse(float(v)) for v in g["mean"]]
        cache[sample_id] = g
        return g

    return root, inputs, resp, lg, edges, binned


def sample_grids(root, edge_count, dec=(3, 7), channels=None):
    """{sample_id: binned frame} for every sample named in comparisons.csv, plus
    the comparison table. Use this for per-condition expression maps; `run` is
    the paired fold-change estimator built on the same bins."""
    root, inputs, resp, lg, edges, binned = _setup(root, edge_count, dec, channels)
    comps = pd.read_csv(root / "metadata" / "comparisons.csv")
    ids = set(comps.experiment_sample_id) | set(comps.control_sample_id)
    return {s: binned(s) for s in sorted(ids)}, comps, inputs, resp, edges


def run(root, edge_count, floor=10, dec=(3, 7), channels=None):
    """edge_count is an int for every input channel, or a {channel: int} dict for
    anisotropic grids - e.g. a fine grid on the two plotted axes and a coarse one
    on the axis that becomes the panel stack, which is how a slicing axis is
    normally binned. `channels` restricts binning to a subset of the run's
    input channels, marginalizing the rest away at the event level. Returns (results_by_contrast_group, {channel: edge array})."""
    root, inputs, resp, lg, edges, binned = _setup(root, edge_count, dec, channels)

    comps = pd.read_csv(root / "metadata" / "comparisons.csv")
    out = {}
    for group, rows in comps.groupby("contrast_group"):
        recs = []
        for r in rows.itertuples():
            e, c = binned(r.experiment_sample_id), binned(r.control_sample_id)
            j = e.join(c, how="inner", lsuffix="_e", rsuffix="_c")
            j = j[(j["size_e"] >= floor) & (j["size_c"] >= floor)
                  & (j.resp_e > 0) & (j.resp_c > 0)]
            sign = 1.0 if str(r.effect_direction) == "activation" else -1.0
            rec = pd.DataFrame({"l2": sign * np.log2(j.resp_e / j.resp_c),
                                "nmin": j[["size_e", "size_c"]].min(axis=1),
                                "rep": r.biological_replicate}, index=j.index)
            recs.append(rec.reset_index())
        allr = pd.concat(recs, ignore_index=True)
        bincols = [f"__bin_{c}" for c in inputs]
        agg = allr.groupby(bincols).agg(mean=("l2", "mean"), size=("l2", "size"),
                                        std=("l2", "std"), nmin=("nmin", "min"))
        tested = agg[agg["size"] >= 3].copy()
        se = tested["std"] / np.sqrt(tested["size"])
        t = tested["mean"] / se.replace(0, np.nan)
        tested["p"] = 2 * stats.t.sf(np.abs(t), tested["size"] - 1)
        tested["q"] = bh(tested["p"].fillna(1.0).to_numpy())
        out[group] = tested
    return out, edges


def parse_edge_spec(text):
    """"17" -> 17;  "APC-A750-A=17,PB450-A=9" -> {...} for anisotropic grids."""
    if "=" not in text:
        return int(text)
    return {kv.split("=")[0].strip(): int(kv.split("=")[1])
            for kv in text.split(",") if kv.strip()}


if __name__ == "__main__":
    root, E = sys.argv[1], parse_edge_spec(sys.argv[2])
    floor = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    res, _ = run(root, E, floor)
    for g, t in res.items():
        fc = 2.0 ** t["mean"]
        print(f"{g:28s} E={E:2d} floor={floor:2d}  tested {len(t):5d}  "
              f"q<0.05 {int((t.q < 0.05).sum()):5d}  median {fc.median():.2f}x  "
              f"max {fc.max():.2f}x  minq {t.q.min():.4f}")
