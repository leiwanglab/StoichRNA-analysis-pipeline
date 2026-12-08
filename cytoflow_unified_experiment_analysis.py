"""Unified experiment-level analysis using the notebook API.

This script mirrors cytoflow_unified_experiment_analysis.ipynb.
"""


# ----------------------------------------------------------------------------
import json
from pathlib import Path

import pandas as pd

from cytoflow_analysis_functions import (
    prepare_notebook_analysis,
    run_notebook_analysis,
)


# ----------------------------------------------------------------------------
# Point this to the experiment folder created by the preprocessing notebook.
DATA_ROOT = Path(r'/path/to/experiment')
EXPERIMENT_CONFIG = DATA_ROOT / 'metadata' / 'experiment.yaml'
CONFIG_ENVIRONMENT = {'CYTOFLOW_DATA_ROOT': str(DATA_ROOT)}

# Notebook outputs are exploratory and must stay outside pipeline runs/.
OUTPUT_FOLDER = DATA_ROOT / 'notebook_analysis'

# False protects an existing non-empty output directory. Set True only
# when intentionally refreshing this notebook's named outputs.
REPLACE_EXISTING_NOTEBOOK_OUTPUTS = False
CHECK_DATA_FILES_AND_HASHES = True
RUN_ANALYSIS = True


# ----------------------------------------------------------------------------
session = prepare_notebook_analysis(
    EXPERIMENT_CONFIG,
    environment=CONFIG_ENVIRONMENT,
    check_data_files=CHECK_DATA_FILES_AND_HASHES,
)
print(pd.DataFrame([session.summary()]).T.rename(columns={0: 'value'}))

if session.plan.event_counts_are_inferential_replicates:
    raise RuntimeError('Unsafe plan: cell events must never be inferential replicates.')
if session.plan.statistics_mode == 'paired_biological_replicate':
    print('Stage 4 inference enabled: inferential unit = paired biological replicate.')
else:
    print('Replicate inference is disabled; outputs will remain descriptive.')


# ----------------------------------------------------------------------------
sample_review_columns = [
    'sample_id', 'fcs_file', 'sample_role', 'biological_replicate',
    'pairing_block', 'condition',
]
comparison_review_columns = [
    'comparison_id', 'contrast_group', 'experiment_sample_id',
    'control_sample_id', 'biological_replicate', 'pairing_block',
    'effect_direction', 'inference_mode', 'resolution_status',
]
samples_review = pd.DataFrame(session.metadata.samples)
comparisons_review = pd.DataFrame(session.metadata.comparisons)
print(samples_review[[c for c in sample_review_columns if c in samples_review]])
print(comparisons_review[[c for c in comparison_review_columns if c in comparisons_review]])


# ----------------------------------------------------------------------------
result = None
if RUN_ANALYSIS:
    result = run_notebook_analysis(
        EXPERIMENT_CONFIG,
        output_path=OUTPUT_FOLDER,
        resume=REPLACE_EXISTING_NOTEBOOK_OUTPUTS,
        environment=CONFIG_ENVIRONMENT,
    )
    print(f'Completed {result.plan.color_count}-color analysis.')
    print(f'Input dimension: {result.plan.input_dimension}')
    print(f'Exploratory outputs: {result.output_path}')
else:
    print('Validation-only mode: set RUN_ANALYSIS=True to execute.')


# ----------------------------------------------------------------------------
if result is not None:
    report_file = result.output_path / 'reports' / 'analysis_execution_summary.json'
    inference_file = result.output_path / 'reports' / 'replicate_inference_status.json'
    if report_file.exists():
        print(pd.DataFrame([json.loads(report_file.read_text())]).T.rename(columns={0: 'value'}))
    if inference_file.exists():
        print(pd.DataFrame([json.loads(inference_file.read_text())]).T.rename(columns={0: 'value'}))

    figure_folders = [
        result.output_path / 'binned_plots',
        result.output_path / 'fold_change_plots',
        result.output_path / 'reports' / 'replicate_heatmaps',
        result.output_path / 'reports' / 'descriptive_intensity_heatmaps',
        result.output_path / 'cotransfection' / 'foldchange_by_biological_replicate',
    ]
    figure_inventory = [
        {'folder': str(folder), 'png_count': len(list(folder.glob('*.png')))}
        for folder in figure_folders if folder.exists()
    ]
    print(pd.DataFrame(figure_inventory))

    preview_paths = []
    for folder in figure_folders:
        if folder.exists():
            preview_paths.extend(sorted(folder.glob('*.png'))[:1])
    for path in preview_paths:
        print(path.relative_to(result.output_path))
        print(path)
