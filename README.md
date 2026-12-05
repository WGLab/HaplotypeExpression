# HaplotypeExpression

Analysis code for evaluating sequence-to-function models using haplotype expression means and contrasts in GTEx and MAGE.

The study compares AlphaGenome, Borzoi, Enformer and a PrediXcan-style linear baseline, and examines target-variant effects in reference and personal haplotype backgrounds.

## Contents

The original directory layout is retained for relative imports and analysis paths.

| Directory | Contents |
| --- | --- |
| `studies/haplotype_expression_benchmark/hapbench/` | Haplotype counting, input adapters, correlation and imbalance analyses |
| `studies/haplotype_expression_benchmark/scripts/` | Sequence construction, model inference, held-out linear training, variant/background analyses |
| `studies/haplotype_expression_benchmark/manuscript/figure/` | Current Figure 1, Figure 2 and Supplementary Figure 1 scripts |
| `studies/haplotype_expression_benchmark/config/` | Track maps and example configuration files |
| `studies/haplotype_expression_benchmark/tests/` | Unit and synthetic-data tests |
| `src/confide_loader/` | Shared FASTA, gene-window and phased-genotype-cache utilities needed by sequence construction |
| `refs/` | AlphaGenome RNA-seq track metadata |

## Installation

Python 3.10 or newer is required. Install analysis dependencies in a dedicated environment:

```bash
python -m pip install -r requirements.txt
cd studies/haplotype_expression_benchmark
python -m unittest discover -s tests -v
```

For model inference, install PyTorch and the matching `alphagenome_pytorch`, `borzoi_pytorch` or `enformer_pytorch` implementation in a suitable GPU environment. Checkpoints are obtained separately; they are not redistributed here. These inference backends are optional for the analysis tests.

Figures require R packages `ggplot2`, `cowplot`, `ggpubr` and `patchwork`, plus `Rscript` and Poppler's `pdftoppm` on PATH. Install Arial to reproduce the manuscript typography.

## Workflow and data

See [the reproduction guide](docs/REPRODUCING.md) for analysis entry points, figure inputs and execution order, and [haplotype counting](docs/HAPLOTYPE_COUNTING.md) for the long-read measurement procedure.

This is a code release. Controlled-access GTEx inputs, individual-level derived tables, model checkpoints and large prediction outputs are not included. Public GTEx metadata fixtures used by the tests are included. Obtain GTEx v9 long-read RNA-seq and phased WGS through AnVIL/dbGaP (phs000424.v9.p2), GTEx phASER/fine-mapping files through the GTEx Portal, and MAGE inputs through BioProject PRJNA851328 and its published data resources (Zenodo 10535719).

Analysis scripts with dated `runs/` or `results_transfer/` paths retain the manuscript's frozen input/output conventions. These directories must be populated with the corresponding inputs before running those scripts; this checkout does not reproduce the full biological analysis without those inputs. Cohort-size assertions intentionally check the manuscript cohort.

The final long-read measurements use phased DNA genotypes and RNA base evidence. Gene assignment references functions from SCOTCH's preprocessing code; it does not run the SCOTCH pipeline. `la_light`, `labels` and the old `hapbench evaluate` command are retained as legacy adapters/test dependencies, not as the final counting or evaluation route.

## Provenance

[SOURCE_MANIFEST.tsv](SOURCE_MANIFEST.tsv) records each copied source file and its original SHA256. Publication changes replace local executable/resource paths with PATH, CLI arguments or environment variables. Statistical computations, seeds and cohort checks are retained. The original project and manuscript are maintained separately.

## Reference

Xu Z, He C, Zhang Y, Hua R, Wang K. [Haplotype-resolved expression provides a cis-specific benchmark for sequence-to-function models](https://www.biorxiv.org/content/10.64898/2026.11.27.769793v1). bioRxiv 2026.11.27.769793; doi: https://doi.org/10.64898/2026.11.27.769793
