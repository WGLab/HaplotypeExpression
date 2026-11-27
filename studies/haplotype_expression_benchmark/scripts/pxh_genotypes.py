#!/usr/bin/env python3
"""Genotype cache for the donor-held-out elastic-net baseline (SERVER_TASK_PREDIXCAN_HELDOUT).

  donors : donors.tsv — every donor with v9 WGS and >= 1 GTEx v8 RNASEQ sample in the 13 mapped tissues; role
           train_pool (not held out) or heldout (heldout_donors.tsv; never used for fitting).
  chrom  : one pass over the v9 phased VCF for one chromosome -> <out>/<chrom>/
             sites.tsv.gz  pos1, ref, alt (biallelic single-base SNVs; positions with > 1 record dropped)
             dosage.npy    int8 [n_sites, n_donors] ALT dosage 0/1/2, -1 missing (donors.tsv order)
             hap.npy       int8 [n_sites, n_heldout, 2] ALT on H1 / H2 for held-out donors; -1 missing or unphased
           Sites kept only if >= 1 ALT allele among train_pool donors (genotype-only, no outcome).
"""
import os
import argparse
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

BCFTOOLS = os.environ.get('HAPBENCH_BCFTOOLS', 'bcftools')


def norm(s):
    import re
    return re.sub(r'[^a-z0-9]', '', s.lower())


def donors(a):
    tm = pd.read_csv(a.tissue_map, sep='\t')
    want = {norm(t): t for t in tm.tissue}
    S = pd.read_csv(a.attributes, sep='\t', dtype=str, usecols=['SAMPID', 'SMTSD', 'SMAFRZE'])
    S['tissue'] = S.SMTSD.fillna('').map(lambda x: want.get(norm(x)))
    S = S[S.tissue.notna() & (S.SMAFRZE == 'RNASEQ')]
    S['donor_id'] = S.SAMPID.str.split('-').str[:2].str.join('-')
    v9 = set(subprocess.run([BCFTOOLS, 'query', '-l', a.vcf], check=True, capture_output=True, text=True).stdout.split())
    held = set(pd.read_csv(a.heldout, sep='\t').donor_id)
    d = sorted(set(S.donor_id) & v9 | (held & v9))
    D = pd.DataFrame({'donor_id': d, 'role': ['heldout' if x in held else 'train_pool' for x in d]})
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    D.to_csv(out / 'donors.tsv', sep='\t', index=False)
    s = dict(donors=len(D), train_pool=int((D.role == 'train_pool').sum()), heldout_in_v9=int((D.role == 'heldout').sum()),
             heldout_listed=len(held), heldout_absent_v9=sorted(held - v9), mapped_rnaseq_samples=len(S))
    (out / 'donors.json').write_text(json.dumps(s, indent=1) + '\n')
    print(s)


def chrom(a):
    out = Path(a.out)
    D = pd.read_csv(out / 'donors.tsv', sep='\t')
    names = D.donor_id.tolist()
    train = (D.role == 'train_pool').to_numpy()
    held_idx = np.flatnonzero(~train)
    od = out / a.chrom
    if (od / 'done.json').exists():
        print('exists'); return
    od.mkdir(parents=True, exist_ok=True)
    cmd = [BCFTOOLS, 'query', '-r', a.chrom, '-s', ','.join(names), '-f', '%POS\t%REF\t%ALT[\t%GT]\n', a.vcf]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 24)
    P, R, A, DS, H = [], [], [], [], []
    counts = {}
    n_rec = 0
    for df in pd.read_csv(p.stdout, sep='\t', header=None, dtype=str, chunksize=50000, na_filter=False, quoting=3):
        pos = df[0].astype(np.int64).to_numpy()
        n_rec += len(pos)
        u, c = np.unique(pos, return_counts=True)
        for x, k in zip(u, c):
            counts[x] = counts.get(x, 0) + k
        ref, alt = df[1].to_numpy().astype(str), df[2].to_numpy().astype(str)
        snv = (np.char.str_len(ref) == 1) & (np.char.str_len(alt) == 1)
        g = df.iloc[:, 3:].to_numpy()[snv]
        a1 = np.where(np.isin(g, ['1|0', '1|1', '1/1', '1/0']), 1, 0)
        a2 = np.where(np.isin(g, ['0|1', '1|1', '1/1', '0/1']), 1, 0)
        miss = ~np.isin(g, ['0|0', '0|1', '1|0', '1|1', '0/0', '0/1', '1/0', '1/1'])
        dos = (a1 + a2).astype(np.int8)
        dos[miss] = -1
        keep = ((dos[:, train] > 0).sum(axis=1) > 0)
        phased = np.char.find(g[:, held_idx].astype(str), '|') >= 0
        h1 = np.where(miss[:, held_idx] | ~phased, -1, a1[:, held_idx]).astype(np.int8)
        h2 = np.where(miss[:, held_idx] | ~phased, -1, a2[:, held_idx]).astype(np.int8)
        P.append(pos[snv][keep]); R.append(ref[snv][keep].astype('U1')); A.append(alt[snv][keep].astype('U1'))
        DS.append(dos[keep]); H.append(np.stack([h1[keep], h2[keep]], axis=-1))
    if p.wait() != 0:
        raise RuntimeError('bcftools failed')
    pos = np.concatenate(P)
    multi = np.array([counts[x] > 1 for x in pos])
    k = ~multi
    np.save(od / 'dosage.npy', np.concatenate(DS)[k])
    np.save(od / 'hap.npy', np.concatenate(H)[k])
    pd.DataFrame({'pos1': pos[k], 'ref': np.concatenate(R)[k], 'alt': np.concatenate(A)[k]}).to_csv(od / 'sites.tsv.gz', sep='\t', index=False)
    s = dict(chrom=a.chrom, records=n_rec, sites_kept=int(k.sum()), dropped_multirecord_positions=int(multi.sum()), donors=len(names), heldout=len(held_idx))
    (od / 'done.json').write_text(json.dumps(s) + '\n')
    print(s)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('donors')
    for k in ('tissue_map', 'attributes', 'vcf', 'heldout', 'out'):
        s.add_argument('--' + k.replace('_', '-'), dest=k, required=True)
    s = sub.add_parser('chrom')
    for k in ('vcf', 'chrom', 'out'):
        s.add_argument('--' + k, required=True)
    a = ap.parse_args()
    {'donors': donors, 'chrom': chrom}[a.cmd](a)


if __name__ == '__main__':
    main()
