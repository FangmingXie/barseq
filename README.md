# barseq

Analysis code for BARseq data: linking single-neuron gene expression to axonal projections. Starting point: the axonal BARseq2 mouse VISp dataset from Majeed et al. 2026 (bioRxiv, [doi:10.64898/2026.09.01.748541](https://doi.org/10.64898/2026.09.01.748541)).

Project notes, plan and log live in the research hub: `research-hub/projects/barseq/`.

## Setup

```bash
conda env create -f environment.yml
conda activate barseq
```

## Data

Data is never committed. Everything lives under `local_data/` (gitignored); code finds it via `src/barseq/paths.py`.

The processed dataset is on Synapse ([syn77214049](https://www.synapse.org/Synapse:syn77214049); needs a free Synapse account and a personal access token). It is a single 11.4 GB `scripts.zip`, the authors' MATLAB reproducibility package (code + data):

```bash
synapse -p <TOKEN> get -r syn77214049 --downloadLocation local_data/raw/majeed2026_barseq2
unzip -q local_data/raw/majeed2026_barseq2/scripts.zip -d local_data/raw/majeed2026_barseq2/extracted
```

The `.mat` files (v5 and v7.3, including MATLAB `string`/`table` objects) are read with `mat-io` via `barseq.io.load_var`. `scripts/02_export_core.py` then writes the analysis-ready files (`cohort.h5ad`, `cells.h5ad`, …) to `local_data/res/02_export_core/`; after that the download can be deleted. Downstream analyses read only the core export.

## Layout

| Path | What |
|---|---|
| `src/barseq/` | Reusable code (installed in editable mode by the conda env) |
| `scripts/` | Runnable analyses |
| `notebooks/` | Exploration |
| `plan/`, `report/` | Plans and results write-ups |
| `local_data/` | Data and outputs (gitignored) |

## Related

- BARseq data processing pipeline (upstream, not included here): https://github.com/chenxy877/barseq-processing
