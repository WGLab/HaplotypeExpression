#!/usr/bin/env python3
"""CPU route for the Fig2 ablation + reference-background arms: device-matched, small shards.

The CPU control gate showed CPU-vs-stored(GPU) drift up to 1.5e-3 relative on raw H1/H2 (up to 0.0026 log2 on the
contrast), comparable to small ablation effects. So on CPU the BEFORE arm is re-predicted too, and the ablation delta
is after_cpu - before_cpu (same device, same numerics); the stored GPU BEFORE is kept only to report drift.

  ablation : <dst>/seq_<p>/shard_j      edited pairs, copied from <src>/seq_<p>/shard_i (subset of rows)
             <dst>/seq_before_<p>/shard_j unedited originals of the SAME keys (FASTA copied from the original LR shard,
                                          hash checked against edit_audit h*_sha256_before)
             keys_r1/<p>_j.tsv and keys_r1/before_<p>_j.tsv are identical.
  refbg    : <dst>/seq_<p>/shard_j      REF/ALT pairs copied from <src>/seq_<p>/shard_000 in chunks.
Chunks never mix source shards (one donor/gene per sequence table, as the predictors require).
"""
import argparse
import csv
import hashlib
import json
import shutil
from collections import defaultdict
from pathlib import Path

PREFIXES = ['enformer', 'borzoi', 'ag_small']
KCOLS = ['sample_id', 'donor_id', 'gene_id', 'tissue']


def read_tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(p, rows, fields):
    with open(p, 'w', newline='') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n', extrasaction='raise')
        w.writeheader()
        w.writerows(rows)


def write_chunk(sd, rows, fields, run_json, files):
    sd.mkdir(parents=True)
    for src in files:
        shutil.copy(src, sd / src.name)
    write_tsv(sd / 'sequences.tsv', rows, fields)
    shutil.copy(run_json, sd / 'run.json')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', choices=['ablation', 'refbg'], required=True)
    ap.add_argument('--src', required=True)
    ap.add_argument('--dst', required=True)
    ap.add_argument('--chunk', type=int, default=40, help='sequences per shard')
    a = ap.parse_args()
    src, dst = Path(a.src), Path(a.dst)
    dst.mkdir(parents=True, exist_ok=False)
    (dst / 'keys_r1').mkdir()
    audit = {}
    if a.mode == 'ablation':
        for r in read_tsv(src / 'edit_audit.tsv'):
            if r['status'] == 'edited':
                audit[(r['prefix'], *[r[c] for c in KCOLS])] = r
    orig_rows = {}
    summary = defaultdict(list)
    for p in PREFIXES:
        j = 0
        for sdir in sorted((src / f'seq_{p}').glob('shard_*')):
            i = sdir.name.split('_')[1]
            seqs = read_tsv(sdir / 'sequences.tsv')
            fields = list(seqs[0])
            keys = read_tsv(src / 'keys_r1' / f'{p}_{i}.tsv')
            by_pair = defaultdict(list)
            for k in keys:
                by_pair[(k['donor_id'], k['gene_id'])].append(k)
            if len(seqs) != len({(r['donor_id'], r['gene_id']) for r in seqs}) or set(by_pair) != {(r['donor_id'], r['gene_id']) for r in seqs}:
                raise SystemExit(f'{sdir}: sequences/keys donor-gene sets differ or repeat')
            for c0 in range(0, len(seqs), a.chunk):
                part = seqs[c0:c0 + a.chunk]
                ks = [k for r in part for k in by_pair[(r['donor_id'], r['gene_id'])]]
                write_chunk(dst / f'seq_{p}' / f'shard_{j:03d}', part, fields, sdir / 'run.json', [sdir / r['fasta_path'] for r in part])
                write_tsv(dst / 'keys_r1' / f'{p}_{j:03d}.tsv', ks, KCOLS)
                if a.mode == 'ablation':
                    brows, bfiles, ofields, orun = [], [], None, None
                    for r in part:
                        k0 = by_pair[(r['donor_id'], r['gene_id'])][0]
                        au = audit[(p, *[k0[c] for c in KCOLS])]
                        od = Path(au['original_shard'])
                        if od not in orig_rows:
                            orig_rows[od] = {(x['donor_id'], x['gene_id']): x for x in read_tsv(od / 'sequences.tsv')}
                        o = orig_rows[od][(r['donor_id'], r['gene_id'])]
                        for k in by_pair[(r['donor_id'], r['gene_id'])]:
                            ak = audit[(p, *[k[c] for c in KCOLS])]
                            if (ak['h1_sha256_before'], ak['h2_sha256_before']) != (o['h1_sha256'], o['h2_sha256']):
                                raise SystemExit(f'{k}: original hash mismatch')
                        if (o['window_start'], o['window_end'], o['tss']) != (r['window_start'], r['window_end'], r['tss']):
                            raise SystemExit(f'{r["donor_id"]} {r["gene_id"]}: window differs between before and after')
                        if bfiles and (od / o['fasta_path']).name in {f.name for f in bfiles}:
                            raise SystemExit('FASTA name collision in before chunk')
                        brows.append(o)
                        bfiles.append(od / o['fasta_path'])
                        ofields = ofields or list(o)
                        orun = orun or od / 'run.json'
                    write_chunk(dst / f'seq_before_{p}' / f'shard_{j:03d}', brows, ofields, orun, bfiles)
                    write_tsv(dst / 'keys_r1' / f'before_{p}_{j:03d}.tsv', ks, KCOLS)
                summary[p].append(dict(shard=j, source_shard=int(i), sequences=len(part), keys=len(ks)))
                j += 1
    # FASTA hash re-check of every copied file against its sequences.tsv
    import gzip
    nchk = 0
    for st in dst.glob('seq_*/shard_*/sequences.tsv'):
        for r in read_tsv(st):
            with gzip.open(st.parent / r['fasta_path'], 'rt') as f:
                recs, cur = [], None
                for line in f:
                    if line.startswith('>'):
                        cur = []
                        recs.append(cur)
                    else:
                        cur.append(line.strip())
            h = [hashlib.sha256(''.join(x).encode()).hexdigest() for x in recs]
            if h != [r['h1_sha256'], r['h2_sha256']]:
                raise SystemExit(f'{st.parent / r["fasta_path"]}: FASTA hash != sequences.tsv')
            nchk += 1
    out = dict(mode=a.mode, src=str(src), chunk=a.chunk, fasta_hash_checked=nchk,
               shards={p: len(v) for p, v in summary.items()}, keys={p: sum(x['keys'] for x in v) for p, v in summary.items()},
               detail=summary)
    (dst / 'reshard.json').write_text(json.dumps(out, indent=1) + '\n')
    print(json.dumps({k: v for k, v in out.items() if k != 'detail'}, indent=1))


if __name__ == '__main__':
    main()
