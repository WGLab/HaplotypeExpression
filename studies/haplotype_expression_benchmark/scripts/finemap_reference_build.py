#!/usr/bin/env python3
"""Reference-background single-SNV arm (SERVER_TASK_FINEMAP_ABLATION.md ADDENDUM).

For each reference_query_id and model: the pure reference window (same FASTA, same window_bounds / AG tier, same
N-masking as prepare_haplotype_sequences.build_pair) with no donor variants, and a copy with only the query SNV set
to ALT. Written in the prepare_haplotype_sequences.py format with H1 = REF window, H2 = ALT window, keyed by
donor_id = sample_id = reference_query_id, so the unchanged predict_*.py scripts give prediction_H1 = REF,
prediction_H2 = ALT for the query's tissue track.
Checks: manifest sha256; FASTA path/size/mtime equal to the fingerprint recorded by the original sequence runs;
window recomputed with the original code equals the window in the original manifests; FASTA base == query REF;
the pair differs at exactly one base; lengths equal.
"""
import os
import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'src'))
import prepare_haplotype_sequences as phs  # noqa: E402

PREFIX_MODEL = {'enformer': 'enformer', 'borzoi': 'borzoi', 'ag_small': 'alphagenome', 'ag_big': 'alphagenome'}
GTF = os.environ.get('HAPBENCH_GTF', 'genes.gtf')
FASTA = os.environ.get('HAPBENCH_FASTA', 'genome.fa')
KCOLS = ['sample_id', 'donor_id', 'gene_id', 'tissue']


def read_tsv(p):
    with open(p, newline='') as h:
        return list(csv.DictReader(h, delimiter='\t'))


def write_tsv(p, rows, fields):
    with open(p, 'w', newline='') as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config-dir', required=True)
    ap.add_argument('--seq-root', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--queries', help='alternative query table (same columns as reference_variants.tsv); manifest count check skipped, '
                                     'its sha256 is recorded in build.json')
    a = ap.parse_args()
    cfg = Path(a.config_dir)
    man = json.loads((cfg / 'manifest.json').read_text())['reference_background']
    for f, want in man['sha256'].items():
        if hashlib.sha256((cfg / f).read_bytes()).hexdigest() != want:
            raise SystemExit(f'{f}: sha256 mismatch')
    Q = read_tsv(a.queries or cfg / 'reference_variants.tsv')
    if len({q['reference_query_id'] for q in Q}) != len(Q) or (not a.queries and len(Q) != man['n_variant_gene_tissue_queries']):
        raise SystemExit('query count / id uniqueness mismatch')
    genes = {q['gene_id'] for q in Q}
    # original windows + FASTA fingerprint from the original manifests
    orig, fps = {}, set()
    for p, model in PREFIX_MODEL.items():
        for f in sorted(Path(a.seq_root).glob(f'seq_{p}/shard_*/sequences.tsv')):
            rows = [r for r in read_tsv(f) if r['gene_id'] in genes]
            if not rows:
                continue
            run = json.loads((f.parent / 'run.json').read_text())
            fps.add(json.dumps(run['source_fingerprints'][0], sort_keys=True))
            for r in rows:
                k = (model, r['gene_id'])
                w = (p, r['chrom'], int(r['window_start']), int(r['window_end']), r['tss'])
                if orig.setdefault(k, w) != w:
                    raise SystemExit(f'{k}: more than one original window')
    fp = phs.fingerprint(FASTA)
    if fps != {json.dumps(fp, sort_keys=True)}:
        raise SystemExit(f'FASTA fingerprint differs from the original runs: {fps} vs {fp}')
    models = phs.gene_models(GTF, genes, True)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    audit, shards = [], defaultdict(list)
    with phs.FastaReader(FASTA) as fasta:
        for q in Q:
            g = models[q['gene_id']]
            for model in ('alphagenome', 'borzoi', 'enformer'):
                row = dict(reference_query_id=q['reference_query_id'], gene_id=q['gene_id'], tissue=q['tissue'], variant_id=q['variant_id'],
                           model=model, chrom=q['chrom'], pos1=q['pos1'], ref=q['ref'], alt=q['alt'])
                o = orig.get((model, q['gene_id']))
                start, end = phs.window(g, model)
                if o is None:
                    row.update(status='no_original_window_for_gene')
                    audit.append(row)
                    continue
                if (o[1], o[2], o[3]) != (g.chrom, start, end):
                    raise SystemExit(f'{q["reference_query_id"]} {model}: recomputed window != original manifest')
                row.update(prefix=o[0], window_start=start, window_end=end, tss=o[4])
                ref = ''.join(b if b in 'ACGT' else 'N' for b in fasta.fetch(g.chrom, start, end).upper())
                idx = int(q['pos1']) - 1 - start
                if q['chrom'] != g.chrom or not 0 <= idx < len(ref):
                    row.update(status='snv_outside_window')
                    audit.append(row)
                    continue
                if ref[idx] != q['ref']:
                    row.update(status=f'reference_base_mismatch: FASTA={ref[idx]}')
                    audit.append(row)
                    continue
                alt = ref[:idx] + q['alt'] + ref[idx + 1:]
                diff = [i for i, (x, y) in enumerate(zip(ref, alt)) if x != y]
                if len(alt) != len(ref) or diff != [idx]:
                    raise SystemExit(f'{q["reference_query_id"]}: pair does not differ at exactly one base')
                row.update(status='built', n_changed=1, ref_sha256=hashlib.sha256(ref.encode()).hexdigest(),
                           alt_sha256=hashlib.sha256(alt.encode()).hexdigest(), snv_index=idx)
                audit.append(row)
                shards[o[0]].append((q, g, start, end, ref, alt, o))
    for p, items in shards.items():
        sd = out / f'seq_{p}' / 'shard_000'
        sd.mkdir(parents=True)
        rows, keys = [], []
        for q, g, start, end, ref, alt, o in items:
            name = q['reference_query_id'] + '.fa.gz'
            with gzip.open(sd / name, 'wt', compresslevel=6) as h:
                for hap, s in (('H1', ref), ('H2', alt)):
                    h.write(f'>{hap}\n')
                    for i in range(0, len(s), 80):
                        h.write(s[i:i + 80] + '\n')
            rows.append(dict(donor_id=q['reference_query_id'], gene_id=q['gene_id'], annotation_gene_id=q['gene_id'], model=PREFIX_MODEL[p],
                             chrom=g.chrom, strand=g.strand, tss=g.tss, window_start=start, window_end=end, window_size=end - start,
                             gene_within_input=int(start <= g.gene_start and g.gene_end <= end), reference_n_bases=sum(b == 'N' for b in ref),
                             h1_sha256=hashlib.sha256(ref.encode()).hexdigest(), h2_sha256=hashlib.sha256(alt.encode()).hexdigest(),
                             fasta_path=name, variant_records=1, variant_positions=1, multiallelic_positions=0))
            keys.append(dict(sample_id=q['reference_query_id'], donor_id=q['reference_query_id'], gene_id=q['gene_id'], tissue=q['tissue']))
        write_tsv(sd / 'sequences.tsv', rows, list(rows[0]))
        run = dict(status='complete', arguments=dict(model=PREFIX_MODEL[p], fasta=FASTA, gtf=GTF, keys='reference_variants.tsv'),
                   coordinate_base=0, sequence_orientation='genomic forward, including minus-strand genes',
                   variant_policy='pure reference window; H2 = H1 with the single query SNV set to ALT', keys=str(a.queries or 'reference_variants.tsv'),
                   source_fingerprints=[fp, phs.fingerprint(FASTA + '.fai')], pairs=len(rows),
                   code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
        (sd / 'run.json').write_text(json.dumps(run, indent=2) + '\n')
        (out / 'keys_r1').mkdir(exist_ok=True)
        write_tsv(out / 'keys_r1' / f'{p}_000.tsv', keys, KCOLS)
    write_tsv(out / 'sequence_audit.tsv', audit, ['reference_query_id', 'gene_id', 'tissue', 'variant_id', 'model', 'chrom', 'pos1', 'ref', 'alt', 'prefix',
                                                 'window_start', 'window_end', 'tss', 'snv_index', 'n_changed', 'ref_sha256', 'alt_sha256', 'status'])
    s = defaultdict(lambda: defaultdict(int))
    for r in audit:
        s[r['model']][r['status'].split(':')[0]] += 1
    summary = dict(queries=len(Q), queries_file=str(a.queries or cfg / 'reference_variants.tsv'),
                   queries_sha256=hashlib.sha256(Path(a.queries or cfg / 'reference_variants.tsv').read_bytes()).hexdigest(), per_model={m: dict(v) for m, v in s.items()}, shards={p: len(v) for p, v in shards.items()},
                   distinct_ref_windows={p: len({(o[0], q['gene_id']) for q, g, *_ , o in v}) for p, v in shards.items()})
    (out / 'build.json').write_text(json.dumps(summary, indent=1) + '\n')
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
