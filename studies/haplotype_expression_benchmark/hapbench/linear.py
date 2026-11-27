"""Signed haplotype elastic-net scores from PredictDB and explicit WGS calls.

No absent-record=reference assumption, no silent partial model prediction.
"""
import argparse
from collections import defaultdict, Counter
import json
import math
from pathlib import Path
import shutil
import sqlite3
import subprocess
import tempfile

from .tables import read_table, write_table, digest


def load_weights(path, wanted, strip_version=False):
    normalize = lambda g: g.split('.')[0] if strip_version else g
    models = defaultdict(list)
    original = {}
    with sqlite3.connect(Path(path).resolve().as_uri() + '?mode=ro', uri=True) as db:
        for gene, varid, ref, effect, weight in db.execute(
                'SELECT gene, varID, ref_allele, eff_allele, weight FROM weights'):
            gid = normalize(gene)
            if gid not in wanted:
                continue
            if gid in original and original[gid] != gene:
                raise ValueError(f'Ambiguous model gene ID: {gid}')
            original[gid] = gene
            weight = float(weight)
            if not math.isfinite(weight):
                raise ValueError(f'Nonfinite model weight: {gene}/{varid}')
            parts = varid.split('_')
            if len(parts) != 5 or parts[4] != 'b38' or not parts[1].isdigit() or int(parts[1]) < 1:
                raise ValueError(f'Expected GRCh38 PredictDB varID: {varid}')
            chrom, pos, vr, va, _ = parts
            if ref == effect or set((ref, effect)) != set((vr, va)):
                raise ValueError(f'Model allele columns disagree with varID: {varid}')
            models[gid].append(dict(chrom=chrom, pos=int(pos)-1, ref=vr, alt=va,
                                    effect=effect, weight=weight, varid=varid))
    for gid, weights in models.items():
        ids = [v['varid'] for v in weights]
        if len(ids) != len(set(ids)):
            raise ValueError(f'Duplicate model variants: {gid}')
    return models


def allele_pair(v, records):
    """Get actual alleles from a complete VCF record, preserving WGS GT order."""
    if any(len(a) != 1 or a not in 'ACGT' for a in (v['ref'], v['alt'])):
        return None, 'unsupported_model_variant'
    matches = [r for r in records if r['ref'] == v['ref'] and v['alt'] in r['alt'].split(',')]
    if not matches:
        return None, 'absent_record' if not records else 'allele_mismatch'
    calls = set()
    for r in matches:
        gt = r['gt']
        sep = '|' if '|' in gt else '/'
        fields = gt.split(sep)
        if len(fields) != 2 or '.' in fields:
            return None, 'missing_or_nondiploid_gt'
        try:
            indices = tuple(int(x) for x in fields)
        except ValueError:
            return None, 'invalid_gt'
        alleles = [r['ref']] + r['alt'].split(',')
        if any(i < 0 or i >= len(alleles) for i in indices):
            return None, 'invalid_gt'
        if sep != '|' and indices[0] != indices[1]:
            return None, 'unphased_het'
        pair = tuple(alleles[i] for i in indices)
        # Third alleles are not reference dosages for the model's biallelic SNP.
        if any(a not in (v['ref'], v['alt']) for a in pair):
            return None, 'other_alt_genotype'
        calls.add(pair)
    if len(calls) != 1:
        return None, 'conflicting_records'
    return next(iter(calls)), ''


def score(weights, calls):
    failures = Counter()
    h1, h2 = [], []
    for v in weights:
        pair, reason = allele_pair(v, calls.get((v['chrom'], v['pos']), []))
        if reason:
            failures[reason] += 1
        else:
            h1.append(v['weight'] * (pair[0] == v['effect']))
            h2.append(v['weight'] * (pair[1] == v['effect']))
    result = dict(n_model=len(weights), n_matched=len(h1),
                  qc_status='complete' if weights and not failures else 'unavailable',
                  missing_reasons=json.dumps(failures, sort_keys=True),
                  score_H1='', score_H2='', predicted_average='', predicted_contrast='')
    if not weights:
        result['missing_reasons'] = json.dumps({'no_gene_model': 1})
    elif not failures:
        a, b = math.fsum(h1), math.fsum(h2)
        if not all(math.isfinite(x) for x in (a, b, a+b, a-b)):
            raise ValueError('Nonfinite linear score')
        result.update(score_H1=a, score_H2=b, predicted_average=(a+b)/2, predicted_contrast=a-b)
    return result


def vcf_calls(path, donor, positions, bcftools):
    if not positions:
        return {}
    calls = defaultdict(list)
    with tempfile.TemporaryDirectory(prefix='hapbench-linear-') as tmp:
        bed = Path(tmp)/'sites.bed'
        bed.write_text(''.join(f'{c}\t{p}\t{p+1}\n' for c, p in sorted(positions)))
        command = [bcftools, 'query', '-R', str(bed), '-s', donor,
                   '-f', '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n', str(path)]
        # Files avoid retaining a whole cohort query in memory or filling stderr pipes.
        with tempfile.TemporaryFile(mode='w+t') as output, tempfile.TemporaryFile(mode='w+t') as err:
            result = subprocess.run(command, stdout=output, stderr=err, text=True)
            if result.returncode:
                err.seek(0)
                raise RuntimeError(f'bcftools failed for {donor}: {err.read()}')
            output.seek(0)
            for line in output:
                c, pos, ref, alt, gt = line.rstrip('\n').split('\t')
                key = (c, int(pos)-1)
                if key in positions:
                    calls[key].append(dict(ref=ref, alt=alt, gt=gt))
    return calls


def run(args):
    rows = list(read_table(args.keys, ('sample_id', 'donor_id', 'gene_id', 'tissue')))
    keys = [(r['sample_id'], r['gene_id']) for r in rows]
    if not rows or len(keys) != len(set(keys)):
        raise ValueError('Empty keys or duplicate sample_id/gene_id')
    bindings = {}
    for r in rows:
        binding = (r['donor_id'], r['tissue'])
        if r['sample_id'] in bindings and bindings[r['sample_id']] != binding:
            raise ValueError('Inconsistent sample/donor/tissue binding')
        bindings[r['sample_id']] = binding
    paths = {}
    for r in read_table(args.models, ('tissue', 'db_path')):
        if r['tissue'] in paths:
            raise ValueError('Duplicate tissue model mapping')
        p = Path(r['db_path'])
        paths[r['tissue']] = p if p.is_absolute() else Path(args.models).resolve().parent/p
    normalize = lambda g: g.split('.')[0] if args.strip_gene_version else g
    models = {t: load_weights(paths[t], {normalize(r['gene_id']) for r in rows if r['tissue']==t},
                              args.strip_gene_version)
              for t in sorted(set(r['tissue'] for r in rows)) if t in paths}
    supplied = defaultdict(lambda: defaultdict(list))
    if args.genotypes:
        for r in read_table(args.genotypes, ('donor_id', 'chrom', 'pos', 'ref', 'alt', 'gt')):
            pos = int(r['pos'])
            if pos < 0:
                raise ValueError('Genotype positions must be 0-based nonnegative')
            supplied[r['donor_id']][r['chrom'], pos].append(r)
    elif not shutil.which(args.bcftools):
        raise ValueError('bcftools is required for --vcf')
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    provenance = dict(status='running', arguments=vars(args),
                      phase_frame='Caller must supply the same chromosome-wide WGS H1/H2 frame as LA reconciliation',
                      prediction_scale='linear_genetic_score',
                      score_definition='Uncentered effect-allele weighted sums; no intercept, no imputation, no log',
                      genotype_policy='Require every model variant; missing/unphased/mismatched calls invalidate pair',
                      keys_sha256=digest(args.keys), models_sha256=digest(args.models),
                      code_sha256=digest(__file__),
                      weight_sha256={t:digest(paths[t]) for t in models})
    source = Path(args.genotypes or args.vcf).resolve()
    stat = source.stat()
    provenance['genotype_source'] = dict(path=str(source), size=stat.st_size, mtime_ns=stat.st_mtime_ns)
    if args.genotypes:
        provenance['genotype_source']['sha256'] = digest(source)
    else:
        provenance['bcftools_version'] = subprocess.check_output([args.bcftools, '--version'], text=True).splitlines()[0]
    report = out/'run.json'
    report.write_text(json.dumps(provenance, indent=2)+'\n')
    predictions = []
    try:
        for donor in sorted(set(r['donor_id'] for r in rows)):
            donor_rows = [r for r in rows if r['donor_id']==donor]
            positions = {(v['chrom'], v['pos']) for r in donor_rows
                         for v in models.get(r['tissue'], {}).get(normalize(r['gene_id']), [])}
            calls = supplied[donor] if args.genotypes else vcf_calls(args.vcf, donor, positions, args.bcftools)
            for r in donor_rows:
                t = r['tissue']
                result = score(models.get(t, {}).get(normalize(r['gene_id']), []), calls)
                if t not in models:
                    result['missing_reasons'] = json.dumps({'no_tissue_model': 1})
                predictions.append({k:r[k] for k in ('sample_id', 'donor_id', 'gene_id', 'tissue')} |
                    dict(model='predixcan', prediction_scale='linear_genetic_score', **result))
        write_table(out/'linear_predictions.tsv', predictions)
        provenance.update(status='complete', rows=len(predictions),
                          complete_pairs=sum(r['qc_status']=='complete' for r in predictions))
    except Exception as exc:
        provenance.update(status='failed', error=str(exc))
        raise
    finally:
        report.write_text(json.dumps(provenance, indent=2)+'\n')
    print(f"Wrote {len(predictions)} rows; {provenance['complete_pairs']} complete pairs to {out}")
    return predictions


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--keys', required=True)
    p.add_argument('--models', required=True, help='TSV: tissue, db_path (relative to this TSV or absolute)')
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument('--vcf', help='Indexed GRCh38 WGS VCF/BCF; sample names must equal donor_id')
    source.add_argument('--genotypes', help='Explicit WGS calls TSV, including 0/0; not the sparse Pass A export')
    p.add_argument('--bcftools', default='bcftools')
    p.add_argument('--strip-gene-version', action='store_true')
    p.add_argument('--out', required=True)
    run(p.parse_args())


if __name__ == '__main__':
    main()
