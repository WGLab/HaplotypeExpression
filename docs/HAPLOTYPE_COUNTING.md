# Long-read haplotype expression measurements

Reads are assigned to annotated genes using functions referenced from SCOTCH's `src/preprocessing.py`. The wrapper loads `sort_multigeneInfo`, `detect_poly_parse`, `poly_tail`, `map_read_to_gene` and `choose_gene_from_meta`. This is reuse of gene-assignment code, not execution of the SCOTCH pipeline; it does not perform SCOTCH transcript discovery or RNA phasing.

Haplotype assignment uses the supplied phased DNA VCF and RNA bases at informative SNVs. With base error probability e, a base supporting H1 or H2 contributes a signed log((1-e)/(e/3)) likelihood ratio. Equal priors are used. Weak, tied or conflicting evidence remains unassigned. Counts are reported for H1, H2, unassigned reads and total gene reads. The library-size denominator uses all assigned gene reads.

From the study directory:

```bash
python -m hapbench.wgs_haplotag --help
python -m hapbench.haplotag_array --help
```

Provide indexed BAM, VCF and FASTA inputs, a matching GTF, and `--scotch-root /path/to/SCOTCH`. Install the dependencies required by that preprocessing module. The original integration used SCOTCH commit `70b8c50cb4545004018f4ddf4d517474adfba710`; its code is not vendored here.

Use `--phase-scope chromosome` only for chromosome-wide phased genotypes, such as the study's SHAPEIT2 inputs. Otherwise the default phase-set handling prevents unrelated phase sets from being combined. `--marker-qc` provides additional marker filtering diagnostics; the manuscript uses baseline WGS haplotag counts.

The complete command line, source hashes and dependency versions are written to `run.json`. For a native gene-assignment integration test:

```bash
SCOTCH_ROOT=/path/to/SCOTCH python -m unittest discover -s tests -p test_wgs_haplotag.py -v
```
