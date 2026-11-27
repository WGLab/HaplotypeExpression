import argparse

from .coverage import coverage
from .evaluate import evaluate
from .export_wgs import export_wgs
from .la_light import adapt, merge_blocks
from .labels import prepare
from .metadata import build_metadata


def main():
    parser = argparse.ArgumentParser(description="Standalone haplotype expression benchmark")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("metadata", help="build tissue-only cohort from public GTEx v9 counts + v8 annotations")
    p.add_argument("--counts", required=True)
    p.add_argument("--attributes", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("export-wgs", help="export the existing Pass A parquet cache (requires pyarrow)")
    p.add_argument("--cache", required=True)
    p.add_argument("--drop-multiallelic", action="store_true",
                   help="remove positions with >1 cache record; written to <donor>.multiallelic_dropped.tsv.gz")
    p.add_argument("--manifest", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("labels", help="align raw LA clusters to WGS and emit QC labels")
    p.add_argument("--manifest", required=True)
    p.add_argument("--config")
    p.add_argument("--out", required=True)
    p = sub.add_parser("la-adapt", help="convert one LA-light output dir to labels inputs")
    p.add_argument("--sample-dir", required=True)
    p.add_argument("--sample-id", required=True)
    p.add_argument("--donor-id", required=True)
    p.add_argument("--prefix", default="gtboth")
    p.add_argument("--split-blocks", action="store_true")
    p.add_argument("--out", required=True)
    p = sub.add_parser("merge-blocks", help="sum per-phase-block oriented counts back to genes")
    p.add_argument("--labels", required=True)
    p.add_argument("--min-block-share", type=float, default=1.0)
    p.add_argument("--out", required=True)
    p = sub.add_parser("coverage", help="independent donors per gene x tissue and per gene")
    p.add_argument("--labels", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("evaluate", help="matched log-scale average/contrast pilot")
    p.add_argument("--labels", required=True)
    p.add_argument("--predictions", required=True)
    p.add_argument("--totals", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--min-donors", type=int, default=3)
    p.add_argument("--min-gene-donors", type=int, default=3)
    p.add_argument("--resamples", type=int, default=1000)
    p.add_argument("--seed", type=int, default=20261011)
    p.add_argument("--prediction-epsilon", type=float, default=1e-6)
    args = parser.parse_args()
    if args.command == "metadata":
        rows = build_metadata(args.counts, args.attributes, args.out)
    elif args.command == "export-wgs":
        rows = export_wgs(args.cache, args.manifest, args.out, args.drop_multiallelic)
    elif args.command == "labels":
        rows = prepare(args.manifest, args.out, args.config)
    elif args.command == "la-adapt":
        rows = adapt(args.sample_dir, args.sample_id, args.donor_id, args.out,
                     prefix=args.prefix, split_blocks=args.split_blocks)
    elif args.command == "merge-blocks":
        rows = merge_blocks(args.labels, args.out, args.min_block_share)
    elif args.command == "coverage":
        rows = coverage(args.labels, args.out)
    else:
        rows = evaluate(args.labels, args.predictions, args.totals, args.out,
                        min_donors=args.min_donors, min_gene_donors=args.min_gene_donors,
                        resamples=args.resamples, seed=args.seed, prediction_epsilon=args.prediction_epsilon)
        if not rows:
            parser.exit(2, "No evaluable tissues; inspect attrition.tsv and run.json.\n")
    print(f"Wrote {len(rows)} rows/groups to {args.out}")


if __name__ == "__main__":
    main()
