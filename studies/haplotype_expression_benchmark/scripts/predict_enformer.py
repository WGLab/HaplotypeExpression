#!/usr/bin/env python3
"""Enformer H1/H2 CAGE predictions from prepare_haplotype_sequences.py output (--model enformer).

Reads the H1/H2 FASTA pairs as-is (no variant re-injection). Checkpoint EleutherAI/enformer-official-rough
(enformer_pytorch). Modality CAGE (FANTOM5), kept separate from the RNA-seq models.

Readout (Enformer paper style): forward and reverse-complement outputs averaged, tissue CAGE track
(unstranded, scale 1, no squashing transform) summed over the union of 128 bp output bins within
+/-1 bin of every annotated transcript TSS of the gene (fixed GTF). TSSs outside the 114,688 bp
output crop are counted, not used. The gene-start-only readout tracked observed expression poorly
(liver pilot Spearman -0.03 vs 0.60 for all TSSs; 9/50 genes peak at the gene start).
Predictions are non-negative, not log-transformed.
"""
import argparse
import gzip
import re
import hashlib
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from hapbench.tables import digest, read_table, write_table

SEQ_LEN, BINS, STRIDE = 196608, 896, 128
CROP = BINS * STRIDE
CHECKPOINT = 'EleutherAI/enformer-official-rough'
HALF = 1  # bins on each side of the TSS bin
READOUT = f'cage_all_transcript_tss_bins_pm{HALF}_union_128bp_mean_fwd_rc_sum_bins'


def transcript_tss(gtf, wanted):
    tss = {}
    with open(gtf) as handle:
        for line in handle:
            f = line.split('\t')
            if line.startswith('#') or len(f) < 9 or f[2] != 'transcript':
                continue
            gid = re.search(r'gene_id "([^"]+)"', f[8])[1]
            if gid in wanted:
                tss.setdefault(gid, set()).add(int(f[3]) - 1 if f[6] == '+' else int(f[4]) - 1)
    missing = wanted - tss.keys()
    if missing:
        raise ValueError(f'genes without GTF transcripts: {sorted(missing)[:5]}')
    return tss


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
    p.add_argument('--sequences', required=True)
    p.add_argument('--keys', required=True, help='donor_id, gene_id, sample_id, tissue')
    p.add_argument('--track-map', required=True)
    p.add_argument('--gtf', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--device', default='cuda', choices=['cuda', 'cpu'])
    p.add_argument('--swap-checks', type=int, default=2)
    p.add_argument('--limit', type=int, default=0)
    p.add_argument('--targets', required=True, help='Enformer targets_human.txt metadata')
    a = p.parse_args()
    import torch
    from enformer_pytorch import Enformer

    seq_dir = Path(a.sequences)
    seq_run = json.loads((seq_dir / 'run.json').read_text())
    if seq_run.get('status') != 'complete' or seq_run['arguments']['model'] != 'enformer':
        raise ValueError('sequences run is not a complete enformer run')
    seqs = {(r['donor_id'], r['gene_id']): r for r in read_table(seq_dir / 'sequences.tsv')}
    tracks = {r['tissue']: r for r in read_table(a.track_map) if r['model'] == 'enformer'}
    targets = {int(r['index']): r for r in read_table(a.targets)}
    for t, r in tracks.items():
        tg = targets[int(r['track_ids'])]
        if tg['description'] != r['track_description'] or (tg['scale'], tg['sum_stat']) != ('1', 'sum') \
                or tg['identifier'][-1] in '+-':
            raise ValueError(f'track map row for {t} does not match Enformer targets / is stranded: {tg}')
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
    if a.limit:
        pairs = pairs[:a.limit]
    tss_all = transcript_tss(a.gtf, {g for _, g in pairs})

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    run_id = hashlib.sha256(json.dumps([CHECKPOINT, READOUT, digest(a.track_map)]).encode()).hexdigest()[:16]
    meta = {'status': 'running', 'prediction_run_id': run_id, 'arguments': vars(a), 'checkpoint': CHECKPOINT,
            'readout_id': READOUT, 'units': 'Enformer CAGE output (target space, scale 1) summed over 3 TSS bins',
            'sequences_run': seq_run.get('arguments'), 'sequences_tsv_sha256': digest(seq_dir / 'sequences.tsv'),
            'keys_sha256': digest(a.keys), 'track_map_sha256': digest(a.track_map), 'targets_sha256': digest(a.targets),
            'gtf_sha256': digest(a.gtf),
            'code_sha256': digest(Path(__file__))}
    (out / 'run.json').write_text(json.dumps(meta, indent=2) + '\n')

    dev = a.device
    gpu = dev == 'cuda'
    model = Enformer.from_pretrained(CHECKPOINT).to(dev).eval()
    lut = torch.zeros(256, 4)
    for i, b in enumerate('ACGT'):
        lut[ord(b), i] = 1.0
    lut = lut.to(dev)
    ids = sorted({int(t['track_ids']) for t in tracks.values()})
    col = {i: j for j, i in enumerate(ids)}

    def forward(seq):
        x = lut[torch.tensor(bytearray(seq.encode()), device=dev).long()].unsqueeze(0)  # (1,L,4); N -> 0
        y = model(x, head='human')
        if tuple(y.shape) != (1, BINS, 5313):
            raise ValueError(f'unexpected Enformer output shape {tuple(y.shape)}')
        yr = model(x.flip(1).flip(2), head='human')[0].flip(0)  # ACGT reversal = complement; unstranded tracks
        return ((y[0] + yr) / 2)[:, ids].float()  # (BINS, n_tracks)

    rows, swaps, timing = [], [], []
    for pair in sorted(set(by_pair) & set(excl)):  # sequence not built: wrapper excluded the window
        for k in by_pair[pair]:
            rows.append(dict(donor_id=pair[0], gene_id=pair[1], sample_id=k['sample_id'], tissue=k['tissue'],
                             model='enformer', status='excluded', reason=excl[pair]))
    if gpu:
        torch.cuda.reset_peak_memory_stats()
    try:
        with torch.no_grad():
            for n, pair in enumerate(pairs):
                s = seqs[pair]
                ws = int(s['window_start'])
                if int(s['window_size']) != SEQ_LEN:
                    raise ValueError(f'{pair}: window size {s["window_size"]}')
                out0 = ws + (SEQ_LEN - CROP) // 2
                tss_bins = sorted({(t - out0) // STRIDE for t in tss_all[pair[1]] if 0 <= t - out0 < CROP})
                if (int(s['tss']) - out0) // STRIDE not in tss_bins:
                    raise ValueError(f'{pair}: gene TSS not among in-crop transcript TSS bins')
                bins = torch.tensor(sorted({b for t in tss_bins for b in range(max(0, t - HALF), min(BINS, t + HALF + 1))}),
                                    device=dev)
                n_tss_outside = len(tss_all[pair[1]]) - sum(0 <= t - out0 < CROP for t in tss_all[pair[1]])
                t0 = time.time()
                h1, h2 = read_pair(seq_dir / s['fasta_path'])
                for h, want in ((h1, s['h1_sha256']), (h2, s['h2_sha256'])):
                    if len(h) != SEQ_LEN or hashlib.sha256(h.encode()).hexdigest() != want:
                        raise ValueError(f'{pair}: FASTA does not match sequences.tsv')
                y1, y2 = forward(h1)[bins].sum(0), forward(h2)[bins].sum(0)
                if gpu:
                    torch.cuda.synchronize()
                timing.append(time.time() - t0)
                if len(swaps) < a.swap_checks:
                    z2, z1 = forward(h2)[bins].sum(0), forward(h1)[bins].sum(0)
                    swaps.append({'donor_id': pair[0], 'gene_id': pair[1],
                                  'max_rel_diff': float(torch.max(torch.abs(torch.cat([z1 - y1, z2 - y2])) /
                                                                  torch.cat([y1, y2]).clamp_min(1e-6)))})
                if s['h1_sha256'] == s['h2_sha256'] and not torch.equal(y1, y2):
                    raise ValueError(f'{pair}: identical H1/H2 gave different predictions')
                for k in by_pair[pair]:
                    t = tracks[k['tissue']]
                    p1, p2 = float(y1[col[int(t['track_ids'])]]), float(y2[col[int(t['track_ids'])]])
                    if not (0 <= p1 < float('inf') and 0 <= p2 < float('inf')):
                        raise ValueError(f'{pair} {k["tissue"]}: non-finite or negative prediction')
                    rows.append(dict(donor_id=pair[0], gene_id=pair[1], sample_id=k['sample_id'], tissue=k['tissue'],
                                     model='enformer', prediction_run_id=run_id, track_id=t['track_ids'],
                                     track_match=t['match'], modality='CAGE', readout_id=READOUT, n_readout_bins=len(bins),
                                     n_tss_outside_crop=n_tss_outside,
                                     prediction_H1=p1, prediction_H2=p2, status='ok', reason=''))
                if (n + 1) % 50 == 0:
                    print(f'{n + 1}/{len(pairs)} pairs, {sum(timing) / len(timing):.2f}s/pair', flush=True)
        fields = ['donor_id', 'gene_id', 'sample_id', 'tissue', 'model', 'prediction_run_id', 'track_id', 'track_match',
                  'modality', 'readout_id', 'n_readout_bins', 'n_tss_outside_crop', 'prediction_H1', 'prediction_H2', 'status', 'reason']
        write_table(out / 'predictions_long.tsv', rows, fields)
        short = ['sample_id', 'gene_id', 'model', 'track_id', 'modality', 'prediction_H1', 'prediction_H2']
        write_table(out / 'predictions.tsv', [{f: r[f] for f in short} for r in rows if r['status'] == 'ok'], short)
        write_table(out / 'swap_checks.tsv', swaps or [{'donor_id': '', 'gene_id': '', 'max_rel_diff': ''}])
        meta.update(status='complete', pairs=len(pairs), rows=len(rows), rows_excluded=sum(r['status'] == 'excluded' for r in rows),
                    seconds_per_pair_mean=sum(timing) / max(len(timing), 1), seconds_total=sum(timing),
                    peak_gpu_mem_gb=torch.cuda.max_memory_allocated() / 1e9 if gpu else None,
                    device=torch.cuda.get_device_name() if gpu else f'cpu x{torch.get_num_threads()} threads',
                    swap_check_max_rel_diff=max((x['max_rel_diff'] for x in swaps), default=None))
    except Exception as exc:
        meta.update(status='failed', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        (out / 'run.json').write_text(json.dumps(meta, indent=2) + '\n')
    print(json.dumps({k: meta[k] for k in ('status', 'pairs', 'seconds_per_pair_mean', 'peak_gpu_mem_gb',
                                           'device', 'swap_check_max_rel_diff')}))


if __name__ == '__main__':
    main()
