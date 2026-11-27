# Reproducing the analyses

All commands below run from `studies/haplotype_expression_benchmark/` after installing dependencies. Data-dependent steps require the input files described by their CLI or source. Scripts with frozen paths use study-relative `runs/` and `results_transfer/` directories; their dates identify analysis versions, not software requirements.

## 1. Measurements and sequences

- `python -m hapbench.wgs_haplotag --help`: long-read gene counting and phased-DNA-guided haplotagging. See [the counting guide](HAPLOTYPE_COUNTING.md).
- `scripts/sr_lr_match.py`, `scripts/sr_lr_phase.py`, `scripts/sr_lr_pairs.py`: matching and orientation of short-read phASER measurements.
- `python -m hapbench.sr_totals --help`: total-count normalization.
- `scripts/prepare_mage_keys.py`: MAGE eligibility and model keys.
- `scripts/prepare_haplotype_sequences.py --help`: H1/H2 model-window FASTA pairs from a phased-genotype cache and reference genome. Shared reader code is included under `src/confide_loader/`.

## 2. Predictions

Use `--help` on `scripts/predict_alphagenome.py`, `predict_borzoi.py`, `predict_enformer.py` and `predict_predixcan.py` for the sequence/key, track-map, annotation and output arguments.

Resource arguments added for standalone use:

| Script | Resource |
| --- | --- |
| `predict_alphagenome.py` | `--weights`: AlphaGenome PyTorch safetensors checkpoint |
| `predict_borzoi.py` | `--checkpoint-dir`: local snapshot of `johahi/borzoi-replicate-0` |
| `predict_enformer.py` | `--targets`: Enformer human target metadata |
| `predict_predixcan.py` | `--predictdb-dir`: PredictDB model databases |

GTEx results use a donor-held-out PrediXcan-style elastic-net baseline. `pxh_genotypes.py`, `pxh_fit.py`, `pxh_checks.py` and `pxh_package.py` contain the server training/scoring implementation. `pxh_fit.py tissue --help` and `pxh_fit.py fit --help` describe inputs. All evaluation donors are excluded from training; learned preprocessing and ancestry PCs are fitted within training partitions. MAGE uses the public GTEx EBV-transformed lymphocyte model.

For the frozen server scripts, set `HAPBENCH_GTF` and `HAPBENCH_FASTA` to the reference files. `pxh_genotypes.py` uses `bcftools` on PATH or `HAPBENCH_BCFTOOLS`. Prepare the job/key/held-out manifests for the desired cohort before training; private manifests are not distributed.

## 3. Correlations, magnitude and direction

The final GTEx correlation chain uses `hapbench.cohort_direct_evaluate` (with the four-model prediction table and `--out runs/cohort_four_models_2026-10-13`), `hapbench.cohort_gene_phasability`, then `scripts/prepare_heldout_figure1.py` to insert held-out linear predictions. The final endpoint analysis is:

```bash
python -m hapbench.random_single_haplotype \
  --source runs/cohort_gene_phasability_heldout_2026-10-14 \
  --out runs/random_single_haplotype_heldout_2026-10-14 --heldout
python -m hapbench.direction_accuracy \
  --source runs/cohort_gene_phasability_heldout_2026-10-14 \
  --out runs/direction_accuracy_heldout_2026-10-14 --heldout
```

`hapbench.haplotype_proportion_audit` prepares GTEx magnitude comparisons. MAGE analyses use `scripts/evaluate_mage_subset200.py`, `bootstrap_mage_subset200.py` and `evaluate_mage_imbalance_direction.py`.

Older modules provide diagnostics and intermediate analyses. In particular, `hapbench evaluate` and `gene_evaluate` are not substitutes for the final common-cohort endpoint analysis above.

## 4. Variant and background analyses

- Candidate preparation: `prepare_finemap_contrast.py`, `query_finemap_genotypes.py`, `merge_finemap_wgs.py`, `match_finemap_controls.py`.
- Sequence arms: `ablate_finemap_pair.py`, `finemap_ablation_build.py`, `finemap_reference_build.py`, `finemap_joint_ref_build.py`. Score these arms with the same model prediction wrappers.
- GTEx direction and magnitude: `evaluate_genetic_direction.py`, `stratify_genetic_distance.py`, `update_fig2_heldout.py`, `test_fig2b_distance.py`.
- Background effects: `analyze_background_2x2.py`, `analyze_matched_bgcontrols.py`, `target_hap_background_effect.py`, `compare_reference_personal_correlations.py`.
- MAGE validation: `prepare_mage_genetic_validation.py`, `query_mage_validation_genotypes.py`, `evaluate_mage_genetic_validation.py`, `test_mage_genetic_distance.py`.

## 5. Figures

The repository includes the current figure scripts, not old figure revisions. The scripts read the following analysis outputs under `runs/`:

| Figure | Inputs |
| --- | --- |
| 1b/c | `random_single_haplotype_heldout_2026-10-14`, `mage_subset200_evaluation_2026-10-16` |
| 1d | `haplotype_proportion_audit_2026-10-13` |
| 1e | `direction_accuracy_heldout_2026-10-14` |
| 2b | `genetic_direction_heldout_2026-10-14` |
| 2c | `background_2x2_2026-10-14` |
| 2d | `matched_bgcontrols_2026-10-14`, `target_hap_background_2026-10-14` |
| 2e | `mage_genetic_validation_2026-10-16` |
| 2f | `reference_personal_correlation_2026-10-14`, matched-control/background outputs |
| S1 | `mage_imbalance_direction_2026-10-16` |

After those outputs exist:

```bash
python manuscript/figure/figure1bc_prepare.py
python manuscript/figure/figure1.py
python manuscript/figure/figure2e_prepare.py
python manuscript/figure/figure2.py
Rscript manuscript/figure/figureS1.R
```

The historical filename `figure2e.R` renders the correlation panel now shown as Figure 2f. `figure2_mage_validation.R` renders Figure 2e. Figure assembly uses the active Python interpreter, `Rscript` and `pdftoppm` on PATH. Figure 1a and 2a are schematics and can be rendered independently without cohort inputs.

## Verification scope

Unit tests cover orientation, sequence editing, normalization, statistical helpers and synthetic counting inputs. Native gene-assignment integration requires an external SCOTCH checkout. Model inference and complete biological reanalysis require the separate checkpoints and cohort data; a successful unit-test run alone does not validate a full rerun of the manuscript.
