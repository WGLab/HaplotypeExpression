#!/usr/bin/env python3
"""PrediXcan (PredictDB GTEx v8 elastic net) per-haplotype linear genetic scores (CPU).

    S_Hk = sum_v weight_v * [allele on WGS haplotype k == eff_allele_v]

Genotypes come from the phased GTEx v9 source VCF, looked up explicitly per model variant;
absence from the Pass A cache is never read as hom-ref. A model variant is used only when the
VCF has exactly one record with alleles {ref_allele, eff_allele} and the donor GT is non-missing.
Strict mode: a donor x gene x tissue gets a score only when every model variant is found
(site present with the model alleles) and the donor GT is non-missing. Otherwise the scores are
left empty (never zero-filled, never a partial sum) with status incomplete and per-cause counts:
site_absent (no VCF record at the position), allele_mismatch (record(s) at the position but none
with the model allele pair), gt_missing (donor GT ./.). Scores stay signed and on the
PredictDB training scale (no log1p, no clipping): prediction_scale=linear_genetic_score.
"""
import argparse
import hashlib
import json
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from hapbench.tables import digest, read_table, write_table


def load_weights(db, wanted):
    """Unversioned ENSG -> [(chrom, pos1, ref_allele, eff_allele, weight)] for wanted genes."""
    con = sqlite3.connect(f'file:{db}?mode=ro', uri=True)
    out, versions = {}, {}
    for gene, varid, ref, eff, w in con.execute('SELECT gene, varID, ref_allele, eff_allele, weight FROM weights'):
        gid = gene.split('.')[0]
        if versions.setdefault(gid, gene) != gene:
            raise ValueError(f'{db}: two versions of {gid}')
        if gid not in wanted:
            continue
        chrom, pos, vref, veff, build = varid.split('_')
        if (vref, veff, build) != (ref, eff, 'b38') or len(ref) != 1 or len(eff) != 1:
            raise ValueError(f'{db}: varID/allele columns disagree or non-SNV: {varid}')
        out.setdefault(gid, []).append((chrom, int(pos), ref, eff, float(w)))
    con.close()
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--keys', required=True, help='donor_id, gene_id, sample_id, tissue')
    p.add_argument('--tissue-map', required=True)
    p.add_argument('--predictdb-dir', required=True)
    p.add_argument('--vcf', required=True, help='phased GTEx v9 VCF (tabix-indexed)')
    p.add_argument('--wgs-cache', help='Pass A parquet; optional cross-check of diploid dosage sums')
    p.add_argument('--out', required=True)
    a = p.parse_args()
    import pysam

    keys = list(read_table(a.keys, ('donor_id', 'gene_id', 'sample_id', 'tissue')))
    tmap = {r['tissue']: r['predictdb_tissue'] for r in read_table(a.tissue_map)}
    missing_t = {k['tissue'] for k in keys} - tmap.keys()
    if missing_t:
        raise ValueError(f'no PredictDB tissue for {sorted(missing_t)}')
    donors = sorted({k['donor_id'] for k in keys})
    vcf = pysam.VariantFile(a.vcf)
    absent = set(donors) - set(vcf.header.samples)
    if absent:
        raise ValueError(f'donors absent from VCF: {sorted(absent)}')
    vcf.subset_samples(donors)

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    dbs = {t: Path(a.predictdb_dir) / f'en_{tmap[t]}.db' for t in {k['tissue'] for k in keys}}
    run_id = hashlib.sha256(json.dumps([sorted((t, digest(d)) for t, d in dbs.items()), digest(Path(__file__))]).encode()).hexdigest()[:16]
    meta = {'status': 'running', 'prediction_run_id': run_id, 'arguments': vars(a),
            'prediction_scale': 'linear_genetic_score', 'weights': 'PredictDB GTEx v8 elastic net (b38 varIDs)',
            'predictdb_sha256': {t: digest(d) for t, d in dbs.items()}, 'keys_sha256': digest(a.keys),
            'tissue_map_sha256': digest(a.tissue_map), 'code_sha256': digest(Path(__file__)),
            'vcf_fingerprint': {'path': str(Path(a.vcf).resolve()), 'size': Path(a.vcf).stat().st_size,
                                'mtime_ns': Path(a.vcf).stat().st_mtime_ns},
            'gene_id_matching': 'PredictDB gene version stripped; keys are unversioned GENCODE v32 IDs',
            'missing_rule': 'strict: any site_absent / allele_mismatch / gt_missing variant -> no score (status=incomplete); no imputation'}
    (out / 'run.json').write_text(json.dumps(meta, indent=2) + '\n')

    weights = {t: load_weights(d, {k['gene_id'] for k in keys if k['tissue'] == t}) for t, d in dbs.items()}
    # One VCF lookup per model variant: (chrom,pos1,ref,eff) -> {donor: (eff on H1, eff on H2) or None} or 'site_absent' / 'allele_mismatch'.
    gts, vcf_ref, n_multi_match = {}, {}, 0
    for t in weights.values():
        for vs in t.values():
            for chrom, pos, ref, eff, _ in vs:
                if (chrom, pos, ref, eff) in gts:
                    continue
                at_pos = [r for r in vcf.fetch(chrom, pos - 1, pos) if r.pos == pos]
                hits = [r for r in at_pos if len(r.alts) == 1 and {r.ref, r.alts[0]} == {ref, eff}]
                if len(hits) > 1:
                    raise ValueError(f'{chrom}:{pos} {ref}/{eff}: {len(hits)} matching VCF records')
                if not hits:
                    gts[chrom, pos, ref, eff] = 'allele_mismatch' if at_pos else 'site_absent'
                    continue
                r = hits[0]
                vcf_ref[chrom, pos, ref, eff] = r.ref
                if r.ref != ref:
                    n_multi_match += 1  # model ref_allele differs from VCF REF; eff_idx handles it
                eff_idx = 1 if r.alts[0] == eff else 0
                calls = {}
                for d in donors:
                    s = r.samples[d]
                    gt = s['GT']
                    if gt is None or None in gt:
                        calls[d] = None
                    elif not s.phased or len(gt) != 2:
                        raise ValueError(f'unphased/non-diploid GT {chrom}:{pos} {d}')
                    else:
                        calls[d] = (int(gt[0] == eff_idx), int(gt[1] == eff_idx))
                gts[chrom, pos, ref, eff] = calls
    rows = []
    for k in keys:
        vs = weights[k['tissue']].get(k['gene_id'])
        base = dict(donor_id=k['donor_id'], gene_id=k['gene_id'], sample_id=k['sample_id'], tissue=k['tissue'],
                    model='predixcan', prediction_run_id=run_id, predictdb_tissue=tmap[k['tissue']],
                    prediction_scale='linear_genetic_score')
        if not vs:
            rows.append(dict(base, S_H1='', S_H2='', predicted_average='', predicted_contrast='', n_weights=0,
                             n_used=0, n_site_absent=0, n_allele_mismatch=0, n_gt_missing=0, n_het=0, n_homeff=0, status='no_model'))
            continue
        s1 = s2 = 0.0
        c = dict(n_used=0, n_site_absent=0, n_allele_mismatch=0, n_gt_missing=0, n_het=0, n_homeff=0)
        for chrom, pos, ref, eff, w in vs:
            g = gts[chrom, pos, ref, eff]
            if isinstance(g, str):
                c['n_' + g] += 1
                continue
            h = g[k['donor_id']]
            if h is None:
                c['n_gt_missing'] += 1
                continue
            c['n_used'] += 1
            c['n_het'] += h[0] != h[1]
            c['n_homeff'] += h[0] == h[1] == 1
            s1 += w * h[0]
            s2 += w * h[1]
        if c['n_used'] == len(vs):
            rows.append(dict(base, S_H1=s1, S_H2=s2, predicted_average=(s1 + s2) / 2, predicted_contrast=s1 - s2,
                             n_weights=len(vs), **c, status='complete'))
        else:
            rows.append(dict(base, S_H1='', S_H2='', predicted_average='', predicted_contrast='',
                             n_weights=len(vs), **c, status='incomplete'))
    fields = list(rows[0])
    write_table(out / 'predictions_long.tsv', rows, fields)

    check = []
    if a.wgs_cache:  # independent source: Pass A cache hap1+hap2 dosage (absent = hom-ref here, by construction)
        import pyarrow.dataset as ds
        cache = ds.dataset(a.wgs_cache, format='parquet', partitioning='hive')
        for d in donors:
            t = cache.to_table(filter=ds.field('donor_id') == d, columns=['chrom', 'pos', 'ref', 'alt', 'hap1', 'hap2']).to_pylist()
            dose = {}
            for r in t:
                dose.setdefault((r['chrom'], r['pos'] + 1), []).append(r)
            for row in (r for r in rows if r['donor_id'] == d and r['status'] == 'complete'):
                tot = 0.0
                for chrom, pos, ref, eff, w in weights[row['tissue']][row['gene_id']]:
                    recs = [r for r in dose.get((chrom, pos), []) if {r['ref'], r['alt']} == {ref, eff}]
                    if recs:
                        n_alt = sum(r['hap1'] + r['hap2'] for r in recs)
                        tot += w * (n_alt if recs[0]['alt'] == eff else 2 - n_alt)
                    elif vcf_ref[chrom, pos, ref, eff] == eff:  # cache hom-ref and eff is the genome REF
                        tot += 2 * w
                check.append(dict(donor_id=d, gene_id=row['gene_id'], tissue=row['tissue'],
                                  diploid_vcf=row['S_H1'] + row['S_H2'], diploid_cache=tot,
                                  abs_diff=abs(row['S_H1'] + row['S_H2'] - tot)))
        write_table(out / 'diploid_check.tsv', check or [{'donor_id': ''}])
    n_ok = sum(r['status'] == 'complete' for r in rows)
    meta.update(status='complete', rows=len(rows), rows_complete=n_ok,
                rows_incomplete=sum(r['status'] == 'incomplete' for r in rows),
                rows_incomplete_site_absent=sum(r['status'] == 'incomplete' and r['n_site_absent'] > 0 for r in rows),
                rows_incomplete_allele_mismatch=sum(r['status'] == 'incomplete' and r['n_allele_mismatch'] > 0 for r in rows),
                rows_incomplete_gt_missing=sum(r['status'] == 'incomplete' and r['n_gt_missing'] > 0 for r in rows),
                model_variants_allele_mismatch=sum(g == 'allele_mismatch' for g in gts.values()),
                rows_no_model=sum(r['status'] == 'no_model' for r in rows),
                model_variants_looked_up=len(gts), model_variants_site_absent=sum(g == 'site_absent' for g in gts.values()),
                model_ref_differs_vcf_ref=n_multi_match,
                diploid_check_max_abs_diff=max((x['abs_diff'] for x in check), default=None),
                diploid_check_n_gt_1e9=sum(x['abs_diff'] > 1e-9 for x in check))
    (out / 'run.json').write_text(json.dumps(meta, indent=2) + '\n')
    print(json.dumps({k: meta[k] for k in ('rows', 'rows_complete', 'rows_incomplete', 'rows_no_model',
                                           'rows_incomplete_site_absent', 'rows_incomplete_allele_mismatch',
                                           'rows_incomplete_gt_missing', 'model_variants_site_absent',
                                           'model_variants_allele_mismatch', 'diploid_check_max_abs_diff', 'diploid_check_n_gt_1e9')}))


if __name__ == '__main__':
    main()
