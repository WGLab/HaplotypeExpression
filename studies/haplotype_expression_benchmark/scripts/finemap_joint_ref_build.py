#!/usr/bin/env python3
"""Joint reference arm D01 for the multi-SNV Fig2 targets (SERVER_TASK_FINEMAP_ABLATION.md ADDENDUM 2026-10-14).

Targets: EXACTLY the targets.tsv rows with n_het_signals > 1 (asserted 24). For each target/model: two identical pure
reference windows R1, R2 (same FASTA, window, AG tier, N-masking as the completed reference arm, i.e.
finemap_reference_build.py); every listed edit of the target is applied jointly, ALT into R1 if GT is 1|0, into R2 if
0|1 (the other hap keeps REF). No other personal variants. Written in prepare_haplotype_sequences.py format with
H1 = R1, H2 = R2, so predict_*.py return prediction_H1 = R1, prediction_H2 = R2.
Checks: manifest sha256; FASTA fingerprint equal to the original runs; window recomputed with the original code equal
to the target's personal-arm window (edit_audit); FASTA base == edit REF; GT in {1|0, 0|1} and consistent with
alt_haplotype; unique positions inside the window; changed positions in R1/R2 == the listed H1/H2 positions exactly;
n changed (R1+R2) == n distinct target SNVs.
Controls (same constructor, same shards' format):
  single_<refvar>: one listed edit (from a completed reference query) -> D01 must equal +/- reference_log2fc;
  pureref_<refvar>: R1 = R2 = pure REF -> both predictions must equal the reference arm's prediction_REF.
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

PREFIX_MODEL = {'enformer': 'enformer', 'borzoi': 'borzoi', 'ag_small': 'alphagenome'}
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


def sha(s):
    return hashlib.sha256(s.encode()).hexdigest()


def construct(ref, start, edits):
    """Apply edits jointly: ALT into R1 for GT 1|0, into R2 for GT 0|1. Returns R1, R2, changed index sets."""
    r1, r2 = list(ref), list(ref)
    want1, want2, seen = set(), set(), set()
    for e in edits:
        i = int(e['pos1']) - 1 - start
        if not 0 <= i < len(ref):
            raise ValueError(f'{e["variant_id"]} outside window')
        if i in seen:
            raise ValueError(f'duplicate position {e["pos1"]}')
        seen.add(i)
        if ref[i] != e['ref']:
            raise ValueError(f'reference base mismatch at {e["chrom"]}:{e["pos1"]}: FASTA={ref[i]} edit REF={e["ref"]}')
        gt, ah = e['GT'], int(float(e['alt_haplotype']))
        if (gt, ah) == ('1|0', 1):
            r1[i] = e['alt']
            want1.add(i)
        elif (gt, ah) == ('0|1', 2):
            r2[i] = e['alt']
            want2.add(i)
        else:
            raise ValueError(f'{e["variant_id"]}: GT {gt} / alt_haplotype {ah} not a consistent phased het')
    r1, r2 = ''.join(r1), ''.join(r2)
    c1 = {i for i, (x, y) in enumerate(zip(ref, r1)) if x != y}
    c2 = {i for i, (x, y) in enumerate(zip(ref, r2)) if x != y}
    if c1 != want1 or c2 != want2 or len(r1) != len(ref) or len(r2) != len(ref) or len(c1) + len(c2) != len(edits):
        raise ValueError('changed-position sets differ from the listed edits')
    return r1, r2, c1, c2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config-dir', required=True)
    ap.add_argument('--edit-audit', required=True, help='personal ablation edit_audit.tsv (windows, personal status)')
    ap.add_argument('--reference-merged', required=True, help='reference_variant_predictions.tsv(.gz) of the CPU reference arm')
    ap.add_argument('--n-single-controls', type=int, default=2, help='single-SNV controls per model (one per ALT hap)')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    cfg = Path(a.config_dir)
    man = json.loads((cfg / 'manifest.json').read_text())
    for f, want in list(man['sha256'].items()) + list(man['reference_background']['sha256'].items()):
        if hashlib.sha256((cfg / f).read_bytes()).hexdigest() != want:
            raise SystemExit(f'{f}: sha256 mismatch')
    T = [t for t in read_tsv(cfg / 'targets.tsv') if int(t['n_het_signals']) > 1]
    if len(T) != 24:
        raise SystemExit(f'expected exactly 24 targets with n_het_signals > 1, got {len(T)}')
    E = defaultdict(list)
    for e in read_tsv(cfg / 'edits.tsv'):
        E[tuple(e[c] for c in KCOLS)].append(e)
    audit_rows = {(r['model'], *[r[c] for c in KCOLS]): r for r in read_tsv(a.edit_audit)}
    fp = phs.fingerprint(FASTA)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    genes = {t['gene_id'] for t in T}
    import pandas as pd
    Q = pd.read_csv(a.reference_merged, sep='\t', dtype=str, engine='python')
    links = read_tsv(cfg / 'reference_target_links.tsv')
    models = phs.gene_models(GTF, genes | set(Q.gene_id), True)
    audit, shards, selected = [], defaultdict(list), []
    with phs.FastaReader(FASTA) as fasta:
        def pure_ref(gene, model):
            g = models[gene]
            start, end = phs.window(g, model)
            return g, start, end, ''.join(b if b in 'ACGT' else 'N' for b in fasta.fetch(g.chrom, start, end).upper())

        for ti, t in enumerate(T, 1):
            k = tuple(t[c] for c in KCOLS)
            es = sorted(E[k], key=lambda e: int(e['pos1']))
            if len(es) < 2:
                raise SystemExit(f'{k}: n_het_signals > 1 but {len(es)} edits')
            selected += [dict(e, target_index=ti) for e in es]
            jid = f'joint_{ti:02d}'
            for p, model in PREFIX_MODEL.items():
                au = audit_rows.get((model, *k))
                row = dict(zip(KCOLS, k), model=model, prefix=p, key_id=jid, kind='joint', n_target_snvs=len({e['pos1'] for e in es}),
                           variant_ids=';'.join(e['variant_id'] for e in es), alt_haplotypes=';'.join(str(int(float(e['alt_haplotype']))) for e in es),
                           gts=';'.join(e['GT'] for e in es), personal_arm_status=au['status'] if au else 'no_personal_row')
                g, start, end, ref = pure_ref(t['gene_id'], model)
                if au is None or (int(au['window_start']), int(au['window_end'])) != (start, end):
                    raise SystemExit(f'{jid} {model}: recomputed window != personal-arm window')
                row.update(window_start=start, window_end=end, tss=g.tss, ref_sha256=sha(ref))
                try:
                    r1, r2, c1, c2 = construct(ref, start, es)
                except ValueError as exc:
                    row.update(status='construct_failed', failure_reason=str(exc))
                    audit.append(row)
                    continue
                row.update(status='built', failure_reason='', R1_sha256=sha(r1), R2_sha256=sha(r2), n_changed_H1=len(c1), n_changed_H2=len(c2))
                audit.append(row)
                shards[p].append((jid, t['tissue'], t['gene_id'], g, start, end, ref, r1, r2))
        # controls
        lk = defaultdict(list)
        for l in links:
            lk[l['reference_query_id']].append(l)
        for p, model in PREFIX_MODEL.items():
            q = Q[(Q.model == model) & (Q.status == 'ok')].sort_values('reference_query_id')
            picked = {}
            for _, r in q.iterrows():
                ls = lk[r.reference_query_id]
                gt = {l['GT'] for l in ls}
                if len(gt) == 1 and next(iter(gt)) not in picked and len(picked) < a.n_single_controls:
                    picked[next(iter(gt))] = (r, ls[0])
            for gt, (r, l) in sorted(picked.items()):
                g, start, end, ref = pure_ref(r.gene_id, model)
                if (start, end) != (int(r.window_start), int(r.window_end)):
                    raise SystemExit(f'control {r.reference_query_id} {model}: window differs from the reference arm')
                e = dict(variant_id=r.variant_id, chrom=r.chrom, pos1=r.pos1, ref=r.REF, alt=r.ALT, GT=gt, alt_haplotype=l['alt_haplotype'])
                r1, r2, c1, c2 = construct(ref, start, [e])
                sid = f'single_{r.reference_query_id}'
                audit.append(dict(sample_id=sid, donor_id=sid, gene_id=r.gene_id, tissue=r.tissue, model=model, prefix=p, key_id=sid, kind='control_single',
                                  n_target_snvs=1, variant_ids=r.variant_id, alt_haplotypes=str(int(float(l['alt_haplotype']))), gts=gt, window_start=start,
                                  window_end=end, tss=g.tss, ref_sha256=sha(ref), R1_sha256=sha(r1), R2_sha256=sha(r2), n_changed_H1=len(c1),
                                  n_changed_H2=len(c2), status='built', failure_reason='', control_reference_query_id=r.reference_query_id,
                                  control_expected_D01=float(r.reference_log2fc) * (1 if gt == '1|0' else -1),
                                  control_reference_prediction_REF=r.prediction_REF, control_reference_prediction_ALT=r.prediction_ALT))
                shards[p].append((sid, r.tissue, r.gene_id, g, start, end, ref, r1, r2))
            r = q.iloc[0]
            g, start, end, ref = pure_ref(r.gene_id, model)
            if sha(ref) != r.ref_sha256:
                raise SystemExit(f'pure-REF control {model}: REF hash differs from the reference arm')
            sid = f'pureref_{r.reference_query_id}'
            audit.append(dict(sample_id=sid, donor_id=sid, gene_id=r.gene_id, tissue=r.tissue, model=model, prefix=p, key_id=sid, kind='control_pureref',
                              n_target_snvs=0, window_start=start, window_end=end, tss=g.tss, ref_sha256=sha(ref), R1_sha256=sha(ref), R2_sha256=sha(ref),
                              n_changed_H1=0, n_changed_H2=0, status='built', failure_reason='', control_reference_query_id=r.reference_query_id,
                              control_reference_prediction_REF=r.prediction_REF))
            shards[p].append((sid, r.tissue, r.gene_id, g, start, end, ref, ref, ref))
    for p, items in shards.items():
        sd = out / f'seq_{p}' / 'shard_000'
        sd.mkdir(parents=True)
        rows, keys = [], []
        for sid, tissue, gene, g, start, end, ref, r1, r2 in items:
            name = sid + '.fa.gz'
            with gzip.open(sd / name, 'wt', compresslevel=6) as h:
                for hap, s in (('H1', r1), ('H2', r2)):
                    h.write(f'>{hap}\n')
                    for i in range(0, len(s), 80):
                        h.write(s[i:i + 80] + '\n')
            rows.append(dict(donor_id=sid, gene_id=gene, annotation_gene_id=gene, model=PREFIX_MODEL[p], chrom=g.chrom, strand=g.strand, tss=g.tss,
                             window_start=start, window_end=end, window_size=end - start, gene_within_input=int(start <= g.gene_start and g.gene_end <= end),
                             reference_n_bases=sum(b == 'N' for b in ref), h1_sha256=sha(r1), h2_sha256=sha(r2), fasta_path=name,
                             variant_records=0, variant_positions=0, multiallelic_positions=0))
            keys.append(dict(sample_id=sid, donor_id=sid, gene_id=gene, tissue=tissue))
        write_tsv(sd / 'sequences.tsv', rows, list(rows[0]))
        run = dict(status='complete', arguments=dict(model=PREFIX_MODEL[p], fasta=FASTA, gtf=GTF, keys='targets.tsv n_het_signals>1 + controls'),
                   coordinate_base=0, sequence_orientation='genomic forward, including minus-strand genes',
                   variant_policy='pure reference windows R1/R2; all target SNVs jointly, ALT on its original phased hap',
                   source_fingerprints=[fp, phs.fingerprint(FASTA + '.fai')], pairs=len(rows),
                   code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
        (sd / 'run.json').write_text(json.dumps(run, indent=2) + '\n')
        (out / 'keys_r1').mkdir(exist_ok=True)
        write_tsv(out / 'keys_r1' / f'{p}_000.tsv', keys, KCOLS)
    afields = KCOLS + ['model', 'prefix', 'key_id', 'kind', 'n_target_snvs', 'variant_ids', 'alt_haplotypes', 'gts', 'personal_arm_status', 'window_start',
                       'window_end', 'tss', 'ref_sha256', 'R1_sha256', 'R2_sha256', 'n_changed_H1', 'n_changed_H2', 'status', 'failure_reason',
                       'control_reference_query_id', 'control_expected_D01', 'control_reference_prediction_REF', 'control_reference_prediction_ALT']
    write_tsv(out / 'sequence_audit.tsv', audit, afields)
    write_tsv(out / 'selected_edits.tsv', selected, list(selected[0]))
    write_tsv(out / 'selected_targets.tsv', T, list(T[0]))
    s = defaultdict(lambda: defaultdict(int))
    for r in audit:
        s[f"{r['kind']} {r['model']}"][r['status']] += 1
    summary = dict(targets=len(T), target_model_rows=sum(1 for r in audit if r['kind'] == 'joint'), edits=len(selected),
                   personal_arm_not_edited=sorted({(r['sample_id'], r['gene_id'], r['personal_arm_status']) for r in audit
                                                   if r['kind'] == 'joint' and r['personal_arm_status'] != 'edited'}),
                   per_kind_model={k: dict(v) for k, v in s.items()}, shards={p: len(v) for p, v in shards.items()})
    (out / 'build.json').write_text(json.dumps(summary, indent=1, default=str) + '\n')
    print(json.dumps(summary, indent=1, default=str))


if __name__ == '__main__':
    main()
