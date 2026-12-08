# Third-party components and dependencies

## Bundled

`cytoflow_analysis_functions.py` contains a checksum-verified snapshot of this
laboratory's internal Cytoflow pipeline source, released here under the same terms as
the rest of the repository (see `LICENSE`). It is the lab's own code; no third-party
source is embedded in it.

## Required at runtime

This software imports **Cytoflow**, which is licensed under the **GNU General Public
License, version 2 or later (GPL-2.0-or-later)**. Cytoflow is not distributed with
this repository; it is installed as a dependency through `environment.yml`.

Nothing here runs without it, so anyone redistributing this software together with
Cytoflow as a combined work should satisfy themselves that they are meeting the
GPL's terms for that combination. Distributing this repository's source on its own,
as here, is the ordinary case of permissively licensed code that imports a
copyleft library.

| dependency | licence |
|---|---|
| cytoflow | GPL-2.0-or-later |
| matplotlib | Python Software Foundation License |
| numpy, pandas, scipy, seaborn, statsmodels, scikit-learn | BSD |
| odrpack, plotly | MIT |
| fcsparser, openpyxl, pyarrow, PyYAML, xlsxwriter | permissive (see each project) |

Licence facts above were read from the installed package metadata for the versions
pinned in `environment.yml`; confirm against your own environment before relying on
them.

## Data

`optional_3d_visualization/data/` and `optional_heatmap_visualization/data/` contain
measured flow-cytometry events and derived summaries from the Csy4/CasE NAND gate
experiment, retained as worked examples.
