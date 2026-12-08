# Cytoflow Jupyter Notebook API 0.5.0

Stable, no-project-install release for experiment-level flow-cytometry work.

Start with `JUPYTER_NOTEBOOK_WORKFLOW_PROTOCOL.md`. The normal order is:

1. `notebooks/01_cytoflow_define_morphology_gates.ipynb`
2. complete `DATA_ROOT/cytoflow_data_input_form.xlsx`
3. `notebooks/02_cytoflow_unified_experiment_analysis.ipynb`
4. optionally `notebooks/03_cytoflow_optional_3d_scatter.ipynb`

5. optionally `notebooks/04_cytoflow_processed_heatmaps.ipynb` for comparable fluorescence/fold-change figures from processed tables

6. optionally `notebooks/05_cytoflow_trajectory_sampling.ipynb` for the best marker ratio and the fold change along it, when the ratios are stochastic; see `trajectory_sampling/README.md`

7. optionally `notebooks/06_cytoflow_cotransfection_ratio_scan.ipynb` to score a designed co-transfection ratio series, as in the NOR and NAND gates; see `optional_cotransfection_ratio_scan/README.md`

## Licence

MIT; see `LICENSE`. Note that this software imports Cytoflow, which is
GPL-2.0-or-later and is installed as a dependency rather than bundled here. See
`THIRD-PARTY.md`.

The notebooks import the adjacent `cytoflow_analysis_functions.py`, which
contains a checksum-verified snapshot of all internal API source. Installing
the `cytoflow-pipeline` project is not required. Third-party dependencies,
including Cytoflow itself, are supplied by `environment.yml`.
