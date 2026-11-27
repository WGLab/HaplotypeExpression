#!/usr/bin/env python3
"""AlphaGenome H1/H2 predictions from prepare_haplotype_sequences.py output (alphagenome_pytorch port).

Reads the H1/H2 FASTA pairs as-is (no variant re-injection); one forward per haplotype, every
requested tissue track read from it. Output is the port's experimental space
(return_scaled_predictions=False: RNA-seq power-law squashing and track_means scaling inverted).

Readout: GTEx polyA RNA-seq track of the tissue (unstranded, 1 bp resolution), summed over the
exon-union positions of the fixed GTF gene. The AG output covers the whole input window; a gene
whose exons do not all fall inside the window is recorded unavailable (never truncated, never TSS).
Forward strand only by default (no reverse-complement ensemble); --rc averages forward and RC.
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

METADATA = ROOT.parents[1] / 'refs' / 'ag_rna_seq_track_metadata.csv'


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


def exon_positions(exons, start, size):
    """Exon-union positions relative to the window; None if any exon leaves the window."""
    pos = set()
    for s, e in exons:
        if s < start or e > start + size:
            return None
        pos.update(range(s - start, e - start))
    return sorted(pos)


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


def validate_track(row, metadata):
    """Keep existing GTEx validation; explicitly support unstranded GM12878 polyA."""
    source = row.get('data_source') or 'gtex'
    if source == 'gtex':
        matched = metadata['gtex_tissue'] == row['track_description']
    elif source == 'encode':
        matched = (row['track_description'] == 'GM12878' and
                   metadata['biosample_name'] == 'GM12878' and
                   metadata['ontology_curie'] == 'EFO:0002784')
    else:
        raise ValueError(f'Unsupported RNA track source: {source}')
    if not matched or (metadata['Assay title'], metadata['strand'], metadata['data_source']) != (
            'polyA plus RNA-seq', '.', source):
        raise ValueError(f'Track map does not match unstranded polyA metadata: {metadata}')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sequences', required=True, help='prepare_haplotype_sequences.py output dir (--model alphagenome)')
    p.add_argument('--keys', required=True, help='donor_id, gene_id, sample_id, tissue')
    p.add_argument('--track-map', required=True)
    p.add_argument('--gtf', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--device', default='cuda', choices=['cuda', 'cpu'])
    p.add_argument('--rc', action='store_true', help='average forward and reverse-complement')
    p.add_argument('--swap-checks', type=int, default=2, help='pairs re-run in H2,H1 order')
    p.add_argument('--limit', type=int, default=0, help='smoke test: first N pairs only')
    p.add_argument('--weights', required=True, help='AlphaGenome PyTorch checkpoint (.safetensors)')
    a = p.parse_args()
    import torch
    import alphagenome_pytorch as agp

    seq_dir = Path(a.sequences)
    seq_run = json.loads((seq_dir / 'run.json').read_text())
    if seq_run.get('status') != 'complete' or seq_run['arguments']['model'] != 'alphagenome':
        raise ValueError('sequences run is not a complete alphagenome run')
    seqs = {(r['donor_id'], r['gene_id']): r for r in read_table(seq_dir / 'sequences.tsv')}
    tracks = {r['tissue']: r for r in read_table(a.track_map) if r['model'] == 'alphagenome'}
    meta_rows = {int(r['']): r for r in read_table(METADATA)}
    for t, r in tracks.items():
        m = meta_rows[int(r['track_ids'])]
        validate_track(r, m)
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
    exons = exon_union(a.gtf, {g for _, g in pairs})

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    sources = {r.get('data_source') or 'gtex' for r in tracks.values()}
    source_label = 'gtex' if sources == {'gtex'} else '_'.join(sorted(sources))
    readout = source_label + '_polyA_rnaseq_1bp_exon_union_sum_experimental_space' + ('_fwd_rc_mean' if a.rc else '_fwd_only')
    run_id = hashlib.sha256(json.dumps([a.weights, readout, digest(a.track_map)]).encode()).hexdigest()[:16]
    meta = {'status': 'running', 'prediction_run_id': run_id, 'arguments': vars(a), 'weights': a.weights,
            'weights_fingerprint': {'size': Path(a.weights).stat().st_size, 'mtime_ns': Path(a.weights).stat().st_mtime_ns},
            'alphagenome_pytorch': agp.__version__, 'readout_id': readout,
            'units': 'AG experimental-space RNA-seq coverage summed over exon-union bases; non-negative, not logged',
            'sequences_run': seq_run.get('arguments'), 'sequences_tsv_sha256': digest(seq_dir / 'sequences.tsv'),
            'keys_sha256': digest(a.keys), 'track_map_sha256': digest(a.track_map),
            'metadata_sha256': digest(METADATA), 'gtf_sha256': digest(a.gtf), 'code_sha256': digest(Path(__file__))}
    (out / 'run.json').write_text(json.dumps(meta, indent=2) + '\n')

    dev = a.device
    gpu = dev == 'cuda'
    model = agp.AlphaGenome.from_pretrained(a.weights).to(dev).eval()
    lut = torch.zeros(256, 4)
    for i, b in enumerate('ACGT'):
        lut[ord(b), i] = 1.0
    lut = lut.to(dev)
    org = torch.tensor([0], device=dev)
    ids = sorted({int(t['track_ids']) for t in tracks.values()})
    col = {i: j for j, i in enumerate(ids)}
    ids_t = torch.tensor(ids, device=dev)

    def forward(seq):
        x = lut[torch.tensor(bytearray(seq.encode()), device=dev).long()].unsqueeze(0)  # (1,L,4); N -> 0
        y = model(x, org, heads=('rna_seq',), resolutions=(1,), return_embeddings=False,
                  return_scaled_predictions=False)['rna_seq'][1]
        if y.shape[:2] != (1, len(seq)) or y.shape[2] < max(ids) + 1:
            raise ValueError(f'unexpected AG rna_seq shape {tuple(y.shape)}')
        y = y[0][:, ids_t].float()  # (L, n_tracks); unstranded GTEx tracks
        if a.rc:  # ACGT channel reversal = complement
            yr = model(x.flip(1).flip(2), org, heads=('rna_seq',), resolutions=(1,), return_embeddings=False,
                       return_scaled_predictions=False)['rna_seq'][1][0][:, ids_t].float().flip(0)
            y = (y + yr) / 2
        return y

    rows, swaps, timing = [], [], []
    for pair in sorted(set(by_pair) & set(excl)):  # sequence not built: wrapper excluded the window
        for k in by_pair[pair]:
            rows.append(dict(donor_id=pair[0], gene_id=pair[1], sample_id=k['sample_id'], tissue=k['tissue'],
                             model='alphagenome', status='excluded', reason=excl[pair]))
    if gpu:
        torch.cuda.reset_peak_memory_stats()
    try:
        with torch.no_grad():
            for n, pair in enumerate(pairs):
                s = seqs[pair]
                size = int(s['window_size'])
                pos = exon_positions(exons[pair[1]], int(s['window_start']), size)
                base = dict(donor_id=pair[0], gene_id=pair[1], model='alphagenome', prediction_run_id=run_id,
                            modality='RNA', readout_id=readout, window_size=size, n_readout_bases=len(pos) if pos else 0)
                if pos is None:
                    for k in by_pair[pair]:
                        rows.append(dict(base, sample_id=k['sample_id'], tissue=k['tissue'],
                                         track_id=tracks[k['tissue']]['track_ids'], track_match=tracks[k['tissue']]['match'],
                                         prediction_H1='', prediction_H2='', status='unavailable',
                                         reason='exon_outside_input_window'))
                    continue
                t0 = time.time()
                h1, h2 = read_pair(seq_dir / s['fasta_path'])
                for h, want in ((h1, s['h1_sha256']), (h2, s['h2_sha256'])):
                    if len(h) != size or hashlib.sha256(h.encode()).hexdigest() != want:
                        raise ValueError(f'{pair}: FASTA does not match sequences.tsv')
                b = torch.tensor(pos, device=dev)
                y1, y2 = forward(h1)[b].sum(0), forward(h2)[b].sum(0)
                if gpu:
                    torch.cuda.synchronize()
                timing.append((size, time.time() - t0))
                if len(swaps) < a.swap_checks:
                    z2, z1 = forward(h2)[b].sum(0), forward(h1)[b].sum(0)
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
                    rows.append(dict(base, sample_id=k['sample_id'], tissue=k['tissue'], track_id=t['track_ids'],
                                     track_match=t['match'], prediction_H1=p1, prediction_H2=p2, status='ok', reason=''))
                if (n + 1) % 20 == 0:
                    print(f'{n + 1}/{len(pairs)} pairs, {sum(x for _, x in timing) / len(timing):.1f}s/pair', flush=True)
        fields = ['donor_id', 'gene_id', 'sample_id', 'tissue', 'model', 'prediction_run_id', 'track_id', 'track_match',
                  'modality', 'readout_id', 'window_size', 'n_readout_bases', 'prediction_H1', 'prediction_H2',
                  'status', 'reason']
        write_table(out / 'predictions_long.tsv', rows, fields)
        short = ['sample_id', 'gene_id', 'model', 'track_id', 'modality', 'prediction_H1', 'prediction_H2']
        write_table(out / 'predictions.tsv', [{f: r[f] for f in short} for r in rows if r['status'] == 'ok'], short)
        write_table(out / 'swap_checks.tsv', swaps or [{'donor_id': '', 'gene_id': '', 'max_rel_diff': ''}])
        by_size = {}
        for size, sec in timing:
            by_size.setdefault(size, []).append(sec)
        meta.update(status='complete', pairs=len(pairs), rows=len(rows), rows_excluded=sum(r['status'] == 'excluded' for r in rows),
                    rows_ok=sum(r['status'] == 'ok' for r in rows),
                    seconds_per_pair_by_window={str(k): sum(v) / len(v) for k, v in sorted(by_size.items())},
                    seconds_total=sum(x for _, x in timing),
                    peak_gpu_mem_gb=torch.cuda.max_memory_allocated() / 1e9 if gpu else None,
                    device=torch.cuda.get_device_name() if gpu else f'cpu x{torch.get_num_threads()} threads',
                    swap_check_max_rel_diff=max((x['max_rel_diff'] for x in swaps), default=None))
    except Exception as exc:
        meta.update(status='failed', error=f'{type(exc).__name__}: {exc}')
        raise
    finally:
        (out / 'run.json').write_text(json.dumps(meta, indent=2) + '\n')
    print(json.dumps({k: meta[k] for k in ('status', 'pairs', 'rows_ok', 'seconds_per_pair_by_window',
                                           'peak_gpu_mem_gb', 'device', 'swap_check_max_rel_diff')}))


if __name__ == '__main__':
    main()
