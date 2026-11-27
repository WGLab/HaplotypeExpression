"""Matched short-read (GTEx v8 phASER) allelic counts for the long-read table.

Pure helpers (stdlib only) for: LR->SR sample matching, SR A/B orientation versus the
current WGS H1/H2, and the left-joined pair rows. Drivers live in scripts/sr_lr_*.py.
"""
import math
import re

MATCH_LEVELS = ('same_aliquot', 'same_specimen', 'donor_tissue_only')


def norm_tissue(name):
    return re.sub(r'[^a-z0-9]', '', name.lower())


def specimen_key(sample_id):
    """GTEX-DONOR-SITE[-Rxx]: donor + tissue-site code (+ brain region), case-insensitive.

    GTEx sample IDs are GTEX-<donor>-<site>[-<brain region>]-SM-<aliquot>; the SM part
    identifies the analyte/aliquot, everything before it the specimen.
    """
    head = sample_id.upper().split('-SM-')[0]
    if head == sample_id.upper():
        raise ValueError(f'not a GTEx sample ID: {sample_id}')
    return head


def match_sample(lr_sample_id, donor_id, tissue, sr_samples):
    """Pick the SR sample for one LR sample by a fixed metadata rule.

    sr_samples: {sr_sample_id: sr_tissue_name}. Preference: same aliquot (identical ID),
    then same specimen with the same tissue, then same donor and tissue only. More than
    one candidate at the best level -> unresolved (no choice by ASE or depth).
    Returns (sr_sample_id or '', match_level or 'unmatched'/'unresolved', reason).
    """
    t = norm_tissue(tissue)
    cand = {s: st for s, st in sr_samples.items() if s.upper().startswith(donor_id.upper() + '-')
            and norm_tissue(st) == t}
    if lr_sample_id in cand:
        return lr_sample_id, 'same_aliquot', 'identical sample ID'
    spec = specimen_key(lr_sample_id)
    levels = (('same_specimen', [s for s in cand if specimen_key(s) == spec]),
              ('donor_tissue_only', [s for s in cand if specimen_key(s) != spec]))
    for level, hits in levels:
        if len(hits) == 1:
            return hits[0], level, f'unique {level} candidate'
        if len(hits) > 1:
            return '', 'unresolved', f'{len(hits)} {level} candidates: ' + ','.join(sorted(hits))
    return '', 'unmatched', 'no SR sample for donor and tissue'


def parse_ab(cell):
    """phASER matrix cell 'A|B' -> (a, b) ints."""
    a, b = cell.split('|')
    return int(a), int(b)


def classify_orientation(n_same, n_flip, min_agreement=0.9):
    """Gene-level SR haplotype A vs WGS H1 from shared phased het anchors.

    same/flipped when >= min_agreement of anchors agree; conflicting otherwise;
    unresolved without anchors. Never uses allelic counts.
    """
    n = n_same + n_flip
    if n == 0:
        return 'unresolved', 0, None
    frac = max(n_same, n_flip) / n
    if frac < min_agreement:
        return 'conflicting', n, n_same / n
    return ('same' if n_same >= n_flip else 'flipped'), n, n_same / n


def contrast(h1, h2):
    if h1 is None or h2 is None:
        return None
    return math.log((h1 + 0.5) / (h2 + 0.5))


def orient_sr(a, b, status):
    """SR (A, B) -> (H1, H2) under a resolved orientation; None for unresolved/conflicting."""
    if status == 'same':
        return a, b
    if status == 'flipped':
        return b, a
    return None, None
