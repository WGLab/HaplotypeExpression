#!/usr/bin/env python3
"""Borzoi H1/H2 predictions from prepare_haplotype_sequences.py output (GPU).

Reads the H1/H2 FASTA pairs as-is (no variant re-injection). One forward pass per
haplotype (plus its reverse complement), all requested tissue tracks read from it.

Readout: GTEx RNA-seq coverage, inverse-transformed to the training coverage scale
(undo_squashed_scale, old_transform), mean over a tissue's replicate tracks, summed
over the exon-union bins (any-overlap) of the fixed GTF gene. A gene whose exons do not
all fall inside the 196608 bp output crop is recorded unavailable; never truncated and
never replaced by a TSS readout. Predictions are non-negative, not log-transformed.
"""
import argparse
import gzip
import hashlib
import json
import re
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from hapbench.tables import digest, read_table, write_table

SEQ_LEN, BINS, STRIDE = 524288, 6144, 32
CROP = BINS * STRIDE
CHECKPOINT = 'johahi/borzoi-replicate-0'
READOUT = 'exon_union_anyoverlap_32bp_crop196608_mean_fwd_rc_then_undo_squash_mean_replicates_sum_bins'


def exon_union(gtf, wanted):
    exons = {}
    with open(gtf) as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            f = line.split('\t')
            if len(f) < 9 or f[2] != 'exon':
                continue
            gid = re.search(r'gene_id "([^"]+)"', f[8])[1]
            if gid in wanted:
                exons.setdefault(gid, []).append((int(f[3]) - 1, int(f[4])))
    missing = wanted - exons.keys()
    if missing:
        raise ValueError(f'genes without GTF exons: {sorted(missing)[:5]}')
    return exons


def exon_bins(exons, window_start):
    """Any-overlap 32 bp bins of the exon union; None if any exon leaves the crop."""
    out0 = window_start + (SEQ_LEN - CROP) // 2
    bins = set()
    for s, e in exons:
        if s < out0 or e > out0 + CROP:
            return None
        bins.update(range((s - out0) // STRIDE, -(-(e - out0) // STRIDE)))
    return sorted(bins)


def read_pair(path):
    seqs, name = {}, None
    with gzip.open(path, 'rt') as handle:
        for line in handle:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:]
                seqs[name] = []
            else:
                seqs[name].append(line)
    if list(seqs) != ['H1', 'H2']:
        raise ValueError(f'{path}: expected exactly H1, H2')
    return ''.join(seqs['H1']), ''.join(seqs['H2'])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sequences', required=True, help='prepare_haplotype_sequences.py output dir')
    p.add_argument('--keys', required=True, help='donor_id, gene_id, sample_id, tissue')
    p.add_argument('--track-map', required=True)
    p.add_argument('--gtf', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--no-rc', action='store_true', help='forward strand only')
    p.add_argument('--swap-checks', type=int, default=3, help='pairs re-run in H2,H1 order')
    p.add_argument('--device', default='cuda', choices=['cuda', 'cpu'])
    p.add_argument('--shard-index', type=int, default=0)
    p.add_argument('--shard-count', type=int, default=1)
    p.add_argument('--checkpoint-dir', required=True, help='Local snapshot of johahi/borzoi-replicate-0')
    a = p.parse_args()
    import torch
    from borzoi_pytorch import Borzoi
    from borzoi_pytorch.pytorch_borzoi_utils import undo_squashed_scale
    import borzoi_pytorch

    seq_dir = Path(a.sequences)
    seq_run = json.loads((seq_dir / 'run.json').read_text())
    if seq_run.get('status') != 'complete' or seq_run['arguments']['model'] != 'borzoi':
        raise ValueError('sequences run is not a complete borzoi run')
    seqs = {(r['donor_id'], r['gene_id']): r for r in read_table(seq_dir / 'sequences.tsv')}
    tracks = {r['tissue']: r for r in read_table(a.track_map) if r['model'] == 'borzoi'}
    targets = {int(r['']): r for r in read_table(Path(borzoi_pytorch.__file__).parent / 'precomputed' / 'targets.txt')}
    for t in tracks.values():
        for i in map(int, t['track_ids'].split(',')):
            tg = targets[i]
            if tg['description'] != t['track_description'] or int(tg['strand_pair']) != i:
                raise ValueError(f'track {i} metadata does not match map / is stranded: {tg}')
            if (float(tg['scale']), float(tg['clip_soft']), tg['sum_stat']) != (0.01, 384.0, 'sum_sqrt'):
                raise ValueError(f'track {i} transform differs from undo_squashed_scale defaults')
    keys = list(read_table(a.keys, ('donor_id', 'gene_id', 'sample_id', 'tissue')))
    by_pair = {}
    for k in keys:
        if k['tissue'] not in tracks:
            raise ValueError(f'no track map for {k["tissue"]}')
        by_pair.setdefault((k['donor_id'], k['gene_id']), []).append(k)
    excl = {(r['donor_id'], r['gene_id']): r['reason'] for r in read_table(seq_dir / 'excluded.tsv')} \
        if (seq_dir / 'excluded.tsv').exists() else {}
    missing = set(by_pair) - set(seqs) - set(excl)
    if missing:
        raise ValueError(f'{len(missing)} key pairs have no sequence, e.g. {sorted(missing)[0]}')
    pairs = sorted(set(by_pair) - set(excl))
    pairs = [x for i, x in enumerate(pairs) if i % a.shard_count == a.shard_index]
    exons = exon_union(a.gtf, {g for _, g in pairs})

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    run_id = hashlib.sha256(json.dumps([CHECKPOINT, READOUT, digest(a.track_map), not a.no_rc,
                                        digest(seq_dir / 'sequences.tsv')]).encode()).hexdigest()[:16]
    snap = Path(a.checkpoint_dir).resolve()
    meta = {'status': 'running', 'prediction_run_id': run_id, 'arguments': vars(a), 'checkpoint': CHECKPOINT,
            'checkpoint_snapshot': str(snap), 'checkpoint_files_sha256': {f.name: digest(f) for f in sorted(snap.iterdir()) if f.is_file()},
            'borzoi_pytorch': getattr(borzoi_pytorch, '__version__', 'see pip'), 'readout_id': READOUT,
            'units': 'predicted GTEx RNA-seq coverage (undo_squashed_scale), summed over exon-union 32 bp bins; non-negative, not logged',
            'sequences_run': seq_run.get('arguments'), 'sequences_tsv_sha256': digest(seq_dir / 'sequences.tsv'),
            'keys_sha256': digest(a.keys), 'track_map_sha256': digest(a.track_map), 'gtf_sha256': digest(a.gtf),
            'code_sha256': digest(Path(__file__))}
    (out / 'run.json').write_text(json.dumps(meta, indent=2) + '\n')

    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    dev = a.device
    gpu = dev == 'cuda'
    model = Borzoi.from_pretrained(str(snap)).to(dev).eval()
    lut = torch.zeros(256, 4)
    for i, b in enumerate('ACGT'):
        lut[ord(b), i] = 1.0
    lut = lut.to(dev)
    all_ids = sorted({i for t in tracks.values() for i in map(int, t['track_ids'].split(','))})
    col = {i: j for j, i in enumerate(all_ids)}

    def forward(seq):
        x = lut[torch.tensor(bytearray(seq.encode()), device=dev).long()].T.unsqueeze(0)  # (1,4,L); N -> 0
        y = model(x, is_human=True)
        if tuple(y.shape) != (1, 7611, BINS):
            raise ValueError(f'unexpected Borzoi output shape {tuple(y.shape)}')
        y = y[0, all_ids]
        if not a.no_rc:  # ACGT channel reversal = complement; GTEx tracks unstranded
            yr = model(x.flip(1).flip(2), is_human=True)[0, all_ids].flip(-1)
            y = (y + yr) / 2
        return undo_squashed_scale(y.float())

    rows, swaps, timing = [], [], []
    for pair in sorted(set(by_pair) & set(excl)):  # sequence not built: wrapper excluded the window
        for k in by_pair[pair]:
            rows.append(dict(donor_id=pair[0], gene_id=pair[1], sample_id=k['sample_id'], tissue=k['tissue'],
                             model='borzoi', status='excluded', reason=excl[pair]))
    if gpu:
        torch.cuda.reset_peak_memory_stats()
    try:
        with torch.no_grad():
            for n, pair in enumerate(pairs):
                s = seqs[pair]
                bins = exon_bins(exons[pair[1]], int(s['window_start']))
                base = dict(donor_id=pair[0], gene_id=pair[1], model='borzoi', prediction_run_id=run_id,
                            modality='RNA', readout_id=READOUT, n_readout_bins=len(bins) if bins else 0)
                if bins is None:
                    for k in by_pair[pair]:
                        rows.append(dict(base, sample_id=k['sample_id'], tissue=k['tissue'],
                                         track_id=tracks[k['tissue']]['track_ids'], track_match=tracks[k['tissue']]['match'],
                                         prediction_H1='', prediction_H2='', status='unavailable',
                                         reason='exon_outside_output_crop'))
                    continue
                t0 = time.time()
                h1, h2 = read_pair(seq_dir / s['fasta_path'])
                for h, want in ((h1, s['h1_sha256']), (h2, s['h2_sha256'])):
                    if len(h) != SEQ_LEN or hashlib.sha256(h.encode()).hexdigest() != want:
                        raise ValueError(f'{pair}: FASTA does not match sequences.tsv')
                b = torch.tensor(bins, device=dev)
                y1, y2 = forward(h1)[:, b].sum(-1), forward(h2)[:, b].sum(-1)
                if gpu:
                    torch.cuda.synchronize()
                timing.append(time.time() - t0)
                if len(swaps) < a.swap_checks:
                    z2, z1 = forward(h2)[:, b].sum(-1), forward(h1)[:, b].sum(-1)
                    swaps.append({'donor_id': pair[0], 'gene_id': pair[1],
                                  'max_rel_diff': float(torch.max(torch.abs(torch.cat([z1 - y1, z2 - y2])) /
                                                                  torch.cat([y1, y2]).clamp_min(1e-6)))})
                if s['h1_sha256'] == s['h2_sha256'] and not torch.equal(y1, y2):
                    raise ValueError(f'{pair}: identical H1/H2 gave different predictions')
                for k in by_pair[pair]:
                    t = tracks[k['tissue']]
                    idx = torch.tensor([col[i] for i in map(int, t['track_ids'].split(','))], device=dev)
                    p1, p2 = float(y1[idx].mean()), float(y2[idx].mean())
                    if not (p1 >= 0 and p2 >= 0) or p1 != p1 or p2 != p2 or p1 == float('inf') or p2 == float('inf'):
                        raise ValueError(f'{pair} {k["tissue"]}: non-finite or negative prediction')
                    rows.append(dict(base, sample_id=k['sample_id'], tissue=k['tissue'], track_id=t['track_ids'],
                                     track_match=t['match'], prediction_H1=p1, prediction_H2=p2, status='ok', reason=''))
                if (n + 1) % 10 == 0:
                    print(f'{n + 1}/{len(pairs)} pairs, {sum(timing) / len(timing):.1f}s/pair', flush=True)
        fields = ['donor_id', 'gene_id', 'sample_id', 'tissue', 'model', 'prediction_run_id', 'track_id', 'track_match',
                  'modality', 'readout_id', 'n_readout_bins', 'prediction_H1', 'prediction_H2', 'status', 'reason']
        write_table(out / 'predictions_long.tsv', rows, fields)
        short = ['sample_id', 'gene_id', 'model', 'track_id', 'modality', 'prediction_H1', 'prediction_H2']
        write_table(out / 'predictions.tsv', [{f: r[f] for f in short} for r in rows if r['status'] == 'ok'], short)
        write_table(out / 'swap_checks.tsv', swaps or [{'donor_id': '', 'gene_id': '', 'max_rel_diff': ''}])
        meta.update(status='complete', pairs=len(pairs), rows=len(rows), rows_excluded=sum(r['status'] == 'excluded' for r in rows),
                    rows_ok=sum(r['status'] == 'ok' for r in rows),
                    seconds_per_pair_mean=sum(timing) / max(len(timing), 1), seconds_total=sum(timing),
                    peak_gpu_mem_gb=torch.cuda.max_memory_allocated() / 1e9 if gpu else None,
                    device=torch.cuda.get_device_name() if gpu else f'cpu x{torch.get_num_threads()} threads',
                    swap_check_max_rel_diff=max((x['max_rel_diff'] for x in swaps), default=None))
    except Exception as exc:
        meta.update(status='failed', error=str(exc))
        raise
    finally:
        (out / 'run.json').write_text(json.dumps(meta, indent=2) + '\n')
    print(json.dumps({k: meta[k] for k in ('status', 'pairs', 'rows_ok', 'seconds_per_pair_mean', 'peak_gpu_mem_gb', 'device')}))


if __name__ == '__main__':
    main()
