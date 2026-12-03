# barseq

Analysis code for BARseq data: linking single-neuron gene expression to axonal projections. Starting point: the axonal BARseq2 mouse VISp dataset from Majeed et al. 2026 (bioRxiv, [doi:10.64898/2026.09.01.748541](https://doi.org/10.64898/2026.09.01.748541)).

Project notes, plan and log live in the research hub: `research-hub/projects/barseq/`.

## Setup

```bash
conda env create -f environment.yml
conda activate barseq
```

## Data

Data is never committed. Download the processed dataset from Synapse ([syn77214049](https://www.synapse.org/Synapse:syn77214049); needs a free Synapse account and token):

```bash
synapse login
synapse get -r syn77214049 --downloadLocation /path/to/data/majeed2026_barseq2
```

Then point the code at it:

```bash
export BARSEQ_DATA=/path/to/data
```

## Layout

| Path | What |
|---|---|
| `src/barseq/` | Reusable code (installed in editable mode by the conda env) |
| `scripts/` | Runnable analyses |
| `notebooks/` | Exploration |

## Related

- BARseq data processing pipeline (upstream, not included here): https://github.com/chenxy877/barseq-processing
