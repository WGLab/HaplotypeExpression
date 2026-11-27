"""Per-gene, tissue-centered evaluation of a versioned LR prediction bundle.

Run: python3 -m hapbench.gene_evaluate --bundle PATH --out NEW_DIRECTORY
Requires numpy, pandas, scipy. Outputs contain controlled derived data.
"""
import argparse
import html
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import ttest_rel

from .tables import digest, new_output, provenance

KEY = ['sample_id', 'gene_id']
COLS = ['observed_average', 'predicted_average', 'observed_contrast', 'predicted_contrast']
BINS = ['<=25%', '(25%,50%]', '(50%,75%]', '>75%']


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fraction_bin(values):
    values = values.copy()
    for boundary in [.25, .5, .75]:
        values = values.mask(np.isclose(values, boundary, rtol=0, atol=1e-12), boundary)
    return pd.cut(values, [-np.inf, .25, .5, .75, np.inf], labels=BINS, right=True)


def load_bundle(bundle, predictions_path=None):
    manifest = json.loads((bundle / 'manifest.json').read_text())
    for name, checksum in manifest['sha256'].items():
        require(digest(bundle / name) == checksum, f'Checksum mismatch: {name}')
    labels = pd.read_csv(bundle / 'la_labels.tsv', sep='\t')
    totals = pd.read_csv(bundle / 'total_counts.tsv', sep='\t')
    preds = pd.read_csv(predictions_path or bundle / 'predixcan_predictions.tsv', sep='\t')
    samples = pd.read_csv(bundle / 'samples.tsv', sep='\t')
    for name, frame, key in [('labels', labels, KEY), ('totals', totals, KEY),
                             ('predictions', preds, KEY + ['model']),
                             ('samples', samples, ['sample_id'])]:
        require(not frame[key].isna().any().any(), f'{name}: missing keys')
        require(not frame.duplicated(key).any(), f'{name}: duplicate keys')
    require(set(labels.sample_id) <= set(samples.sample_id), 'Unknown label sample')
    require(not labels.duplicated(['donor_id', 'tissue', 'gene_id']).any(),
            'Multiple libraries per donor/tissue/gene; resolve replicates first')
    check = labels.merge(samples[['sample_id', 'donor_id', 'tissue']], on='sample_id',
                         suffixes=('', '_sample'), validate='many_to_one')
    for col in ['donor_id', 'tissue']:
        require((check[col] == check[col + '_sample']).all(), f'Label/sample {col} mismatch')
    require(np.isfinite(totals[['n_reads_all', 'library_size']]).all().all(), 'Nonfinite totals')
    require((totals.n_reads_all >= 0).all() and (totals.library_size > 0).all(), 'Invalid totals')
    lib = totals.groupby('sample_id').agg(total=('n_reads_all', 'sum'),
                                        size=('library_size', 'first'), sizes=('library_size', 'nunique'))
    require((lib.sizes == 1).all() and np.allclose(lib.total, lib['size']),
            'Library size does not equal full gene count sum')
    frame = labels.merge(totals[KEY + ['n_reads_all', 'library_size']], on=KEY,
                         how='left', validate='one_to_one')
    require(frame.library_size.notna().all(), 'Missing total-count row')
    require(np.allclose(frame.n_total, frame.n_reads_all), 'Label/total count mismatch')
    frame['phasable_depth'] = frame.n_H1 + frame.n_H2
    known = frame.phasable_depth.notna()
    require((frame.loc[known, ['n_H1', 'n_H2']] >= 0).all().all(), 'Negative hap counts')
    require((frame.loc[known, 'phasable_depth'] <= frame.loc[known, 'n_total'] + 1e-7).all(),
            'Haplotype counts exceed total')
    require(np.allclose(frame.loc[known, 'phasable_depth'], frame.loc[known, 'kept_phasable']),
            'Haplotype sum differs from kept_phasable')
    # Reconstructed fractional hap counts can sum to 19.999999999999996 at depth 20.
    require(((frame.eligible.eq(1) == (frame.kept_phasable >= 20)) |
             np.isclose(frame.kept_phasable, 20, rtol=0, atol=1e-8)).all(),
            'Bundle eligibility differs from oriented depth >=20')
    frame['phasable_frac'] = (frame.phasable_depth / frame.n_total.replace(0, np.nan)).clip(0, 1)
    frame['fraction_bin'] = fraction_bin(frame.phasable_frac)
    frame['observed_average'] = np.log2(1 + 1e6 * frame.n_reads_all / frame.library_size)
    frame['observed_contrast'] = np.log2((frame.n_H1 + .5) / (frame.n_H2 + .5))
    # Validate metadata against all shared keys, including unavailable predictions.
    shared = labels[KEY + ['donor_id', 'tissue']].merge(preds, on=KEY, suffixes=('_lr', ''))
    for col in ['donor_id', 'tissue']:
        require((shared[col] == shared[col + '_lr']).all(), f'Prediction {col} mismatch')
    outputs, audits = [], []
    for model, pred in preds.groupby('model'):
        merged = frame.merge(pred.drop(columns=['donor_id', 'tissue']), on=KEY,
                             how='left', validate='one_to_one')
        merged['model'] = model
        reason = np.where(~merged.eligible.eq(1), 'label_depth_below_20_or_unoriented',
                          np.where(merged.qc_status.isna(), 'no_prediction_row',
                                   np.where(merged.qc_status.eq('complete'), 'matched', 'prediction_unavailable')))
        merged['match_status'] = reason
        audits.append(merged[KEY + ['donor_id', 'tissue', 'model', 'eligible', 'phasable_frac',
                                   'match_status', 'missing_reasons']])
        matched = merged[merged.match_status.eq('matched')].copy()
        require(np.isfinite(matched[COLS]).all().all(), 'Nonfinite complete prediction/label')
        outputs.append(matched)
    return pd.concat(outputs, ignore_index=True), pd.concat(audits, ignore_index=True), lib


def gene_metrics(rows, donor_weights=None):
    """Recenter after selection; donor weights are shared across genes/tissues."""
    data = rows.copy()
    data['weight'] = (1.0 if donor_weights is None else data.donor_id.map(donor_weights).fillna(0.0))
    data = data[data.weight > 0].copy()
    if data.empty:
        return pd.DataFrame(), data
    gkeys = ['gene_id', 'tissue']
    data['group_n_donors'] = data.groupby(gkeys).donor_id.transform('nunique')
    data['used_in_correlation'] = data.group_n_donors >= 2
    used = data[data.used_in_correlation].copy()
    for col in COLS:
        used['_weighted'] = used[col] * used.weight
        mean = used.groupby(gkeys)._weighted.transform('sum') / used.groupby(gkeys).weight.transform('sum')
        residual = used[col] - mean
        # Constant floating-point predictions can leave tiny nonzero residuals.
        # Scale-relative tolerance preserves genuinely small score units.
        used['_abs'] = used[col].abs()
        tolerance = 64 * np.finfo(float).eps * used.groupby(gkeys)._abs.transform('max')
        used[col + '_centered'] = residual.mask(residual.abs() <= tolerance, 0.0)
        data[col + '_centered'] = used[col + '_centered']
    base = data.groupby('gene_id').agg(n_matched_rows=('sample_id', 'size'))
    info = used.groupby('gene_id').agg(n_rows=('sample_id', 'size'),
                                      n_unique_donors=('donor_id', 'nunique'),
                                      n_tissues=('tissue', 'nunique'),
                                      median_phasable_frac=('phasable_frac', 'median'),
                                      median_phasable_depth=('phasable_depth', 'median'))
    info['n_within_group_dimensions'] = info.n_rows - info.n_tissues
    result = base.join(info)
    for c in ['n_rows', 'n_unique_donors', 'n_tissues', 'n_within_group_dimensions']:
        result[c] = result[c].fillna(0).astype(int)
    for endpoint in ['average', 'contrast']:
        x = used['observed_' + endpoint + '_centered']
        y = used['predicted_' + endpoint + '_centered']
        sums = pd.DataFrame({'gene_id': used.gene_id, 'xx': used.weight*x*x,
                             'yy': used.weight*y*y, 'xy': used.weight*x*y}).groupby('gene_id').sum()
        result['r_' + endpoint] = (sums.xy / np.sqrt(sums.xx * sums.yy)).clip(-1, 1)
    result['exclusion_reason'] = ''
    insufficient = result.n_within_group_dimensions < 2
    result.loc[insufficient, 'exclusion_reason'] = 'fewer_than_2_within_group_dimensions'
    zero = result[['r_average', 'r_contrast']].isna().any(axis=1) & ~insufficient
    result.loc[zero, 'exclusion_reason'] = 'zero_residual_variance'
    result.loc[insufficient, ['r_average', 'r_contrast']] = np.nan
    result['delta_r'] = result.r_contrast - result.r_average
    return result.reset_index(), data.drop(columns=['weight'])


def summarize(metrics, model, stratum, n_input):
    ok = metrics[metrics.exclusion_reason.eq('')]
    d = ok.delta_r
    test = ttest_rel(ok.r_contrast, ok.r_average) if len(ok) > 1 else None
    return dict(model=model, stratum=stratum, n_matched_rows=n_input,
                n_genes_candidate=len(metrics), n_genes_paired=len(ok),
                median_r_average=ok.r_average.median(), median_r_contrast=ok.r_contrast.median(),
                mean_delta_r=d.mean(), median_delta_r=d.median(),
                fraction_delta_positive=(d > 0).mean() if len(d) else np.nan,
                nominal_paired_t=test.statistic if test else np.nan,
                nominal_paired_p=test.pvalue if test else np.nan)


def make_svg(summary, metrics, path):
    """Standalone SVG; fixed random scatter subsampling affects drawing only."""
    width, height = 1000, 220 + 270 * len(summary)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
             '<rect width="100%" height="100%" fill="white"/>',
             '<style>text{font-family:Arial,sans-serif;fill:#263345;font-size:14px}</style>',
             '<text x="35" y="32" font-size="21">PrediXcan: average versus allelic contrast</text>',
             '<text x="35" y="58">Gene × tissue mean-centered; no SD scaling. Each point is one gene.</text>',
             '<text x="35" y="81">Above diagonal: contrast correlation exceeds average. Strata have different gene sets.</text>']
    for i, row in summary.iterrows():
        y0 = 115 + 270*i
        sub = metrics[(metrics.model == row.model) & (metrics.stratum == row.stratum) & metrics.exclusion_reason.eq('')]
        if len(sub) > 2500:
            sub = sub.sample(2500, random_state=20261012)
        x0, side = 90, 205
        parts += [f'<rect x="{x0}" y="{y0}" width="{side}" height="{side}" fill="#f7f9fc" stroke="#bbc5d0"/>',
                  f'<path d="M {x0} {y0+side} L {x0+side} {y0}" stroke="#9ba8b6" stroke-dasharray="4,4"/>']
        for r in sub.itertuples():
            x = x0 + (r.r_average+1)/2*side
            y = y0 + (1-r.r_contrast)/2*side
            parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="1.5" fill="#227b91" fill-opacity=".22"/>')
        for v in [-1, 0, 1]:
            parts.append(f'<text x="{x0+(v+1)/2*side-6}" y="{y0+side+20}">{v}</text>')
            parts.append(f'<text x="{x0-26}" y="{y0+(1-v)/2*side+5}">{v}</text>')
        parts += [f'<text x="{x0+30}" y="{y0+side+43}">r(average)</text>',
                  f'<text x="{x0-68}" y="{y0+105}" transform="rotate(-90 {x0-68} {y0+105})">r(contrast)</text>']
        lines = [f'{row.model} | {row.stratum}', f'Paired genes: {row.n_genes_paired:,}; matched rows: {row.n_matched_rows:,}',
                 f'Median r average: {row.median_r_average:.3f}', f'Median r contrast: {row.median_r_contrast:.3f}',
                 f'Mean paired delta r: {row.mean_delta_r:.3f}', f'Genes with delta r > 0: {row.fraction_delta_positive:.1%}']
        if 'donor_bootstrap_ci_low' in row and pd.notna(row.donor_bootstrap_ci_low):
            lines.append(f'Donor-bootstrap 95% interval: [{row.donor_bootstrap_ci_low:.3f}, {row.donor_bootstrap_ci_high:.3f}]')
        for j, line in enumerate(lines):
            parts.append(f'<text x="350" y="{y0+25+j*25}">{html.escape(line)}</text>')
    parts.append('</svg>')
    path.write_text('\n'.join(parts))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bundle', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--resamples', type=int, default=200)
    parser.add_argument('--seed', type=int, default=20261012)
    args = parser.parse_args()
    require(args.resamples >= 0, 'Negative resample count')
    out = new_output(args.out)
    matched, audit, libraries = load_bundle(args.bundle)
    audit.to_csv(out/'row_matching_audit.tsv', sep='\t', index=False)
    libraries.to_csv(out/'library_sizes.tsv', sep='\t')
    audit.groupby(['model', 'match_status']).size().rename('n_rows').to_csv(out/'attrition.tsv', sep='\t')
    results, summaries, all_centered, draws = [], [], [], []
    rng = np.random.default_rng(args.seed)
    donors = sorted(matched.donor_id.unique())
    weights = [dict(zip(donors, rng.multinomial(len(donors), np.ones(len(donors))/len(donors))))
               for _ in range(args.resamples)]
    for model, model_rows in matched.groupby('model'):
        for stratum in ['all'] + BINS:
            rows = model_rows if stratum == 'all' else model_rows[model_rows.fraction_bin == stratum]
            metrics, centered = gene_metrics(rows)
            if metrics.empty:
                continue
            metrics['model'], metrics['stratum'] = model, stratum
            centered['stratum'] = stratum
            results.append(metrics)
            all_centered.append(centered)
            summary = summarize(metrics, model, stratum, len(rows))
            # Fixed original valid gene panel; some genes become undefined in a draw.
            # Record changing evaluable coverage, never replace undefined r with zero.
            panel = set(metrics.loc[metrics.exclusion_reason.eq(''), 'gene_id'])
            bootrows = rows[rows.gene_id.isin(panel)]
            values, sizes = [], []
            for b, w in enumerate(weights):
                bm, _ = gene_metrics(bootrows, w)
                good = bm[bm.exclusion_reason.eq('')] if not bm.empty else bm
                value = good.delta_r.mean() if len(good) else np.nan
                values.append(value)
                sizes.append(len(good))
                draws.append(dict(model=model, stratum=stratum, draw=b, n_genes=len(good), mean_delta_r=value))
            finite = np.array(values)[np.isfinite(values)]
            summary.update(donor_bootstrap_valid_draws=len(finite),
                           donor_bootstrap_ci_low=np.quantile(finite, .025) if len(finite) else np.nan,
                           donor_bootstrap_ci_high=np.quantile(finite, .975) if len(finite) else np.nan,
                           donor_bootstrap_median_genes=np.median(sizes) if sizes else np.nan)
            summaries.append(summary)
            print(f'{model} {stratum}: {summary["n_genes_paired"]} genes; mean delta={summary["mean_delta_r"]:.4f}', flush=True)
    metrics = pd.concat(results, ignore_index=True)
    summary = pd.DataFrame(summaries)
    metrics.to_csv(out/'gene_metrics.tsv', sep='\t', index=False)
    summary.to_csv(out/'summary.tsv', sep='\t', index=False)
    sensitivity, common_summary = [], []
    for (model, stratum), group in metrics.groupby(['model', 'stratum'], sort=False):
        for threshold in [2, 5, 10]:
            sub = group[group.n_within_group_dimensions >= threshold]
            rec = summarize(sub, model, stratum, 0)
            rec.pop('n_matched_rows')
            rec['min_within_group_dimensions'] = threshold
            sensitivity.append(rec)
    pd.DataFrame(sensitivity).to_csv(out/'information_sensitivity.tsv', sep='\t', index=False)
    for model, group in metrics.groupby('model'):
        valid = group[group.exclusion_reason.eq('')]
        common = set.intersection(*(set(valid.loc[valid.stratum.eq(s), 'gene_id']) for s in BINS))
        for stratum in BINS:
            sub = valid[valid.gene_id.isin(common) & valid.stratum.eq(stratum)]
            common_summary.append(dict(model=model, stratum=stratum, n_common_genes=len(sub),
                                       mean_delta_r=sub.delta_r.mean()))
    pd.DataFrame(common_summary).to_csv(out/'common_strata_genes.tsv', sep='\t', index=False)
    pd.concat(all_centered, ignore_index=True).to_csv(out/'matched_centered_rows.tsv.gz', sep='\t', index=False)
    pd.DataFrame(draws, columns=['model', 'stratum', 'draw', 'n_genes', 'mean_delta_r']).to_csv(out/'donor_bootstrap.tsv', sep='\t', index=False)
    make_svg(summary, metrics, out/'average_contrast.svg')
    report = ['# LR–PrediXcan initial analysis', '',
              'Observed average = log2(1 + CPM), using full LA gene-count library sizes. '
              'Observed contrast = log2((H1+0.5)/(H2+0.5)). PrediXcan scores remain signed, unlogged.', '',
              'Phasable fraction = (H1+H2)/total. Fixed bins: <=25%, (25%,50%], (50%,75%], >75%. '
              'Rows are matched before gene×tissue mean subtraction; no SD scaling. '
              'Singleton tissue groups are removed. At least two within-group dimensions and '
              'nonzero variance for both endpoints are required; this is a permissive diagnostic threshold.', '',
              '| Fraction | Paired genes | Median r average | Median r contrast | Mean delta r |',
              '|---|---:|---:|---:|---:|']
    for r in summary.itertuples():
        report.append(f'| {r.stratum} | {r.n_genes_paired} | {r.median_r_average:.4f} | {r.median_r_contrast:.4f} | {r.mean_delta_r:.4f} |')
    report += ['', 'Interpretation limits: strata contain different rows and genes; a trend is not a causal '
               'effect of phasable fraction. Paired t-test p-values in summary.tsv are nominal because '
               'genes share donors. Donor bootstrap resamples whole donors across tissues and genes '
               'and recomputes centering and eligibility. Its intervals are exploratory: the evaluable '
               'gene subset changes per draw (counts provided), and genes are not resampled. '
               'Low-dimensional gene correlations can be extreme. Library-size normalization alone '
               'does not fully correct RNA composition. No sequence-model or SR measurements are in '
               'this input bundle. Missing prediction rows are not automatically reclassified as no_gene_model. '
               'Bundle eligibility flags are preserved at floating-point depth-20 boundaries. '
               'information_sensitivity.tsv reports thresholds of 2/5/10 within-group dimensions; '
               'common_strata_genes.tsv reports the intersection of genes evaluable in all four bins.', '',
               'Detailed per-gene and sample-level files are controlled-access derived data; keep them '
               'in the authorized workspace and do not commit them.']
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out, list(args.bundle.glob('*.tsv'))+[args.bundle/'manifest.json'],
               dict(normalization='log2(1+CPM)', allele_pseudocount=.5, fraction_bins=BINS,
                    min_phasable_depth=20, min_within_group_dimensions=2,
                    sd_scaling=False, resamples=args.resamples, seed=args.seed,
                    numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
                    command=sys.argv),
               dict(matched_rows=len(matched), models=list(matched.model.unique())))


if __name__ == '__main__':
    main()
