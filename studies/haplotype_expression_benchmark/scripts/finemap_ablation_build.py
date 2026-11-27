#!/usr/bin/env python3
"""Server adapter for the Fig2 joint high-PIP SNV REF ablation (SERVER_TASK_FINEMAP_ABLATION.md).

Builds, per model prefix, sequence shards in the exact prepare_haplotype_sequences.py format (sequences.tsv + H1/H2
FASTA + run.json) so the unchanged predict_*.py scripts run on them, plus matching keys_r1 shards.

  after   : the ORIGINAL H1/H2 pair of the prediction manifests (seq_<prefix>/shard_*/sequences.tsv of the LR rounds,
            FASTA hash re-checked) edited by ablate_finemap_pair.refize_pair with this target's edit rows (all listed
            SNVs -> REF on both haplotypes). Window, anchor, length, orientation and all other bases unchanged.
            Same donor/gene with different edit sets (tissue-specific) go to different shards (the predictors key
            sequences by donor/gene); identical donor/gene/edit-set rows share one sequence.
  control : unedited original pairs for a sample of targets (copied FASTA, same hashes) to measure numerical drift.
Checks: manifest sha256, every target has edits and every edit a target, original FASTA hash == manifest hash,
changed positions == the listed ALT-hap positions (helper), total changes == number of distinct listed SNVs.
"""
import argparse
import csv
import gzip
import hashlib
import json
import random
import shutil
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ablate_finemap_pair import refize_pair  # noqa: E402

PREFIX_MODEL = {'enformer': 'enformer', 'borzoi': 'borzoi', 'ag_small': 'alphagenome', 'ag_big': 'alphagenome'}
KCOLS = ['sample_id', 'donor_id', 'gene_id', 'tissue']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_tsv(p):
    with open(p, newline='') as h:
        return list(csv.DictReader(h, delimiter='\t'))


def write_tsv(p, rows, fields):
    with open(p, 'w', newline='') as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def read_pair(path):
    seqs, name = {}, None
    with gzip.open(path, 'rt') as h:
        for line in h:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:]
                seqs[name] = []
            else:
                seqs[name].append(line)
    if list(seqs) != ['H1', 'H2']:
        raise ValueError(f'{path}: expected exactly H1, H2')
    return ''.join(seqs['H1']), ''.join(seqs['H2'])


def write_pair(path, h1, h2):
    with gzip.open(path, 'wt', compresslevel=6) as h:
        for name, s in (('H1', h1), ('H2', h2)):
            h.write(f'>{name}\n')
            for i in range(0, len(s), 80):
                h.write(s[i:i + 80] + '\n')


def index_originals(root, prefixes, pairs):
    """(prefix, donor, gene) -> (shard_dir, row) for the wanted donor/gene pairs."""
    idx = {}
    for p in prefixes:
        for f in sorted(Path(root).glob(f'seq_{p}/shard_*/sequences.tsv')):
            for r in read_tsv(f):
                k = (r['donor_id'], r['gene_id'])
                if k not in pairs:
                    continue
                old = idx.get((p, *k))
                if old and (old[1]['h1_sha256'], old[1]['h2_sha256'], old[1]['window_start']) != (r['h1_sha256'], r['h2_sha256'], r['window_start']):
                    raise ValueError(f'{p} {k}: two different original sequences')
                idx.setdefault((p, *k), (f.parent, r))
    return idx


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config-dir', required=True)
    ap.add_argument('--seq-root', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--n-control', type=int, default=24, help='unedited control targets per prefix')
    a = ap.parse_args()
    cfg = Path(a.config_dir)
    man = json.loads((cfg / 'manifest.json').read_text())
    for f, want in man['sha256'].items():
        if sha(cfg / f) != want:
            raise SystemExit(f'{f}: sha256 mismatch')
    T = read_tsv(cfg / 'targets.tsv')
    E = read_tsv(cfg / 'edits.tsv')
    tkeys = {tuple(t[c] for c in KCOLS) for t in T}
    if len(tkeys) != len(T) or len(T) != man['n_targets']:
        raise SystemExit('targets not unique / count mismatch')
    edits = defaultdict(list)
    for e in E:
        k = tuple(e[c] for c in KCOLS)
        if k not in tkeys:
            raise SystemExit(f'edit without target: {k}')
        edits[k].append(e)
    if set(edits) != tkeys:
        raise SystemExit(f'{len(tkeys - set(edits))} targets without edits')
    if sum(map(len, edits.values())) != man['n_edit_associations']:
        raise SystemExit('edit association count mismatch')
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    pairs = {(t['donor_id'], t['gene_id']) for t in T}
    idx = index_originals(a.seq_root, PREFIX_MODEL, pairs)
    audit, status, built = [], [], defaultdict(list)
    for t in T:
        k = tuple(t[c] for c in KCOLS)
        es = sorted(edits[k], key=lambda e: int(e['pos1']))
        eset = ';'.join(f"{e['chrom']}:{e['pos1']}:{e['ref']}>{e['alt']}:h{int(float(e['alt_haplotype']))}" for e in es)
        for p, model in PREFIX_MODEL.items():
            o = idx.get((p, t['donor_id'], t['gene_id']))
            if o is None:
                continue
            d, r = o
            h1, h2 = read_pair(d / r['fasta_path'])
            if hashlib.sha256(h1.encode()).hexdigest() != r['h1_sha256'] or hashlib.sha256(h2.encode()).hexdigest() != r['h2_sha256']:
                raise SystemExit(f'{d}/{r["fasta_path"]}: original FASTA does not match manifest')
            row = dict(zip(KCOLS, k), model=model, prefix=p, edit_set=eset, n_edited_snvs=len({e['pos1'] for e in es}),
                       original_shard=str(d), window_start=r['window_start'], window_end=r['window_end'], tss=r['tss'],
                       h1_sha256_before=r['h1_sha256'], h2_sha256_before=r['h2_sha256'])
            try:
                a1, a2 = refize_pair(h1, h2, r['chrom'], int(r['window_start']), es)
            except (ValueError, AssertionError) as exc:
                row.update(status=f'edit_failed: {exc}')
                audit.append(row)
                continue
            n1 = sum(x != y for x, y in zip(h1, a1))
            n2 = sum(x != y for x, y in zip(h2, a2))
            if n1 + n2 != row['n_edited_snvs']:
                raise SystemExit(f'{k} {p}: {n1}+{n2} changes != {row["n_edited_snvs"]} listed SNVs')
            row.update(n_changed_H1=n1, n_changed_H2=n2, h1_sha256_after=hashlib.sha256(a1.encode()).hexdigest(),
                       h2_sha256_after=hashlib.sha256(a2.encode()).hexdigest(), status='edited')
            audit.append(row)
            built[p].append((t, r, d, a1, a2, row))
    for p in PREFIX_MODEL:
        # distinct donor/gene/edit-set -> one sequence; different edit sets of one donor/gene -> different shards
        seqs = {}
        for t, r, d, a1, a2, row in built[p]:
            seqs.setdefault((t['donor_id'], t['gene_id'], row['edit_set']), (r, d, a1, a2, []))[4].append(t)
        slot = defaultdict(int)
        shards = defaultdict(list)
        for (dn, g, es), v in sorted(seqs.items()):
            i = slot[(dn, g)]
            slot[(dn, g)] += 1
            shards[i].append(((dn, g, es), v))
        for i, items in sorted(shards.items()):
            sd = out / f'seq_{p}' / f'shard_{i:03d}'
            sd.mkdir(parents=True)
            rows, keys = [], []
            for (dn, g, es), (r, d, a1, a2, ts) in items:
                name = hashlib.sha256(f'{dn}|{g}|{es}'.encode()).hexdigest()[:24] + '.fa.gz'
                write_pair(sd / name, a1, a2)
                rows.append(dict(r, h1_sha256=hashlib.sha256(a1.encode()).hexdigest(), h2_sha256=hashlib.sha256(a2.encode()).hexdigest(),
                                 fasta_path=name))
                keys += [{c: t[c] for c in KCOLS} for t in ts]
            write_tsv(sd / 'sequences.tsv', rows, list(rows[0]))
            orig = json.loads((items[0][1][1] / 'run.json').read_text())
            orig.update(ablation=dict(task='SERVER_TASK_FINEMAP_ABLATION', intervention='listed high-PIP SNVs -> REF on both haplotypes',
                                      helper_sha256=sha(Path(__file__).parent / 'ablate_finemap_pair.py'), adapter_sha256=sha(__file__),
                                      targets_sha256=man['sha256']['targets.tsv'], edits_sha256=man['sha256']['edits.tsv']))
            (sd / 'run.json').write_text(json.dumps(orig, indent=2, default=str) + '\n')
            (out / 'keys_r1').mkdir(exist_ok=True)
            write_tsv(out / 'keys_r1' / f'{p}_{i:03d}.tsv', keys, KCOLS)
            status.append(dict(prefix=p, shard=i, sequences=len(rows), keys=len(keys)))
    # unedited controls: random targets per prefix, spread over tissues
    rng = random.Random(20261013)
    ctrl = out / 'control'
    cstat = []
    for p in PREFIX_MODEL:
        byt = defaultdict(list)
        for t, r, d, a1, a2, row in built[p]:
            byt[t['tissue']].append((t, r, d))
        pick, seen = [], set()
        tissues = sorted(byt)
        while len(pick) < a.n_control and any(byt.values()):
            for ti in tissues:
                if byt[ti] and len(pick) < a.n_control:
                    c = byt[ti].pop(rng.randrange(len(byt[ti])))
                    if (c[0]['donor_id'], c[0]['gene_id']) not in seen:
                        seen.add((c[0]['donor_id'], c[0]['gene_id']))
                        pick.append(c)
        if not pick:
            continue
        sd = ctrl / f'seq_{p}' / 'shard_000'
        sd.mkdir(parents=True)
        rows, keys = [], []
        for t, r, d in pick:
            shutil.copy(d / r['fasta_path'], sd / r['fasta_path'])
            rows.append(r)
            keys.append({c: t[c] for c in KCOLS})
        write_tsv(sd / 'sequences.tsv', rows, list(rows[0]))
        shutil.copy(pick[0][2] / 'run.json', sd / 'run.json')
        (ctrl / 'keys_r1').mkdir(parents=True, exist_ok=True)
        write_tsv(ctrl / 'keys_r1' / f'{p}_000.tsv', keys, KCOLS)
        cstat.append(dict(prefix=p, keys=len(keys), tissues=len({k['tissue'] for k in keys})))
    fields = KCOLS + ['model', 'prefix', 'status', 'edit_set', 'n_edited_snvs', 'n_changed_H1', 'n_changed_H2', 'window_start', 'window_end', 'tss',
                      'h1_sha256_before', 'h2_sha256_before', 'h1_sha256_after', 'h2_sha256_after', 'original_shard']
    write_tsv(out / 'edit_audit.tsv', audit, fields)
    per_model = defaultdict(lambda: defaultdict(int))
    for r in audit:
        per_model[r['model']][r['status'].split(':')[0]] += 1
    have = defaultdict(set)
    for r in audit:
        have[r['model']].add(tuple(r[c] for c in KCOLS))
    summary = dict(targets=len(T), edit_associations=len(E), distinct_donor_gene_editsets=len({(t['donor_id'], t['gene_id'], ';'.join(sorted(e['variant_id'] for e in edits[tuple(t[c] for c in KCOLS)]))) for t in T}),
                   per_model={m: dict(v) for m, v in per_model.items()},
                   targets_without_original_sequence={m: len(tkeys - have[m]) for m in ('alphagenome', 'borzoi', 'enformer')},
                   shards=status, controls=cstat)
    (out / 'build.json').write_text(json.dumps(summary, indent=1) + '\n')
    print(json.dumps({k: v for k, v in summary.items() if k != 'shards'}, indent=1))


if __name__ == '__main__':
    main()
