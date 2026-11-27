"""Exact single-target background decomposition; no summed single-SNV approximations."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'results_transfer/2026-10-14_finemap_ablation/finemap_ablation_2026-10-14'
OUT = ROOT / 'runs/background_2x2_2026-10-14'
MODELS = ['alphagenome', 'borzoi', 'enformer']
KEY = ['sample_id', 'donor_id', 'gene_id', 'tissue']


def cluster_ci(frame, values, cluster, seed=20261014):
    """Percentile CI for a row-weighted mean, resampling entire clusters."""
    tmp = pd.DataFrame({'cluster': frame[cluster].to_numpy(), 'v': np.asarray(values, float)})
    agg = tmp.groupby('cluster').v.agg(['sum', 'count'])
    rng = np.random.default_rng(seed)
    ids = rng.integers(0, len(agg), (2000, len(agg)))
    boot = agg['sum'].to_numpy()[ids].sum(1) / agg['count'].to_numpy()[ids].sum(1)
    return np.quantile(boot, [.025, .975])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    a = pd.read_csv(SOURCE / 'ablation_predictions.tsv.gz', sep='\t')
    r = pd.read_csv(SOURCE / 'reference_variant_predictions.tsv.gz', sep='\t')
    t = pd.read_csv(ROOT / 'config/finemap_ablation/targets.tsv', sep='\t')
    links = pd.read_csv(ROOT / 'config/finemap_ablation/reference_target_links.tsv', sep='\t')
    assert not a.duplicated(KEY + ['model']).any()
    assert not r.duplicated(['reference_query_id', 'model']).any()
    assert not t.duplicated(KEY).any()
    singles = t[t.n_het_signals == 1].copy()
    link = singles[KEY].merge(links, on=KEY, validate='one_to_many')
    assert not link.duplicated(KEY).any()
    assert len(link) == len(singles)
    assert set(link.alt_haplotype) <= {1, 2}
    assert np.array_equal(np.sign(link.afc) * np.where(link.alt_haplotype == 1, 1, -1),
                          link.merge(t[KEY + ['genetic_direction']], on=KEY, validate='one_to_one').genetic_direction)
    ref = link.merge(r[r.status == 'ok'], on=['reference_query_id', 'gene_id', 'tissue', 'variant_id'], validate='many_to_many', suffixes=('', '_ref'))
    assert (ref.pos1 == ref.pos1_ref).all()
    assert not ref.duplicated(KEY + ['model']).any()
    ref['E_ref'] = ref.reference_log2fc * np.where(ref.alt_haplotype == 1, 1, -1)
    d = a[a.status == 'ok'].merge(ref[KEY + ['model', 'reference_query_id', 'E_ref', 'pos1', 'tss']],
                                  on=KEY + ['model'], validate='one_to_one')
    d = d.merge(t[KEY + ['LR_matches_genetics', 'SR_matches_genetics', 'LR_amplitude_supported', 'SR_amplitude_supported']],
                on=KEY, validate='many_to_one')
    assert (d.n_edited_snvs == 1).all()
    for arm in ['before', 'after']:
        calculated = np.log2((d[f'prediction_H1_{arm}'] + 1e-6) / (d[f'prediction_H2_{arm}'] + 1e-6))
        np.testing.assert_allclose(calculated, d[f'contrast_{arm}'], atol=1e-12)
    np.testing.assert_allclose(np.log2((r.prediction_ALT + 1e-6) / (r.prediction_REF + 1e-6)), r.reference_log2fc, atol=1e-12)
    d['D00'] = 0.
    d['D01'] = d.E_ref
    d['D10'] = d.contrast_after
    d['D11'] = d.contrast_before
    d['E_bg'] = d.D11 - d.D10
    d['B'] = d.D10
    d['I'] = d.E_bg - d.E_ref
    np.testing.assert_allclose(d.D11, d.E_ref + d.B + d.I, atol=1e-12)
    np.testing.assert_allclose(d.E_bg, d.delta_contrast, atol=1e-12)
    for x in ['E_ref', 'E_bg', 'B', 'I', 'D11']:
        d['aligned_' + x] = d[x] * d.genetic_direction
    d['LR_supported'] = d.LR_matches_genetics & d.LR_amplitude_supported
    d['SR_supported'] = d.SR_matches_genetics & d.SR_amplitude_supported
    assert (d.LR_supported | d.SR_supported).all()
    d['distance_group'] = np.where(abs(d.pos1 - d.tss) <= 10000, 'proximal_10kb', 'distal_10kb')
    # Freeze identical observations across models, reporting exclusions explicitly.
    counts = d.groupby(KEY).model.nunique()
    common = counts[counts == len(MODELS)].reset_index()[KEY]
    d = d.merge(common, on=KEY, validate='many_to_one')
    d.to_csv(OUT / 'paired_2x2.tsv.gz', sep='\t', index=False)
    a.merge(t[KEY + ['n_het_signals']], on=KEY, validate='many_to_one').query('n_het_signals > 1').to_csv(
        OUT / 'multiple_target_ablation_only.tsv', sep='\t', index=False)
    summaries, effects, transitions, conditional = [], [], [], []
    for subset, mask in [('union', np.ones(len(d), bool)), ('LR', d.LR_supported), ('SR', d.SR_supported),
                         ('both', d.LR_supported & d.SR_supported),
                         ('proximal', d.distance_group == 'proximal_10kb'), ('distal', d.distance_group == 'distal_10kb')]:
        for model, g in d[mask].groupby('model'):
            if not len(g):
                continue
            base = dict(subset=subset, model=model, n=len(g), n_genes=g.gene_id.nunique(), n_donors=g.donor_id.nunique())
            for x in ['E_ref', 'E_bg', 'D11']:
                correct = (g['aligned_' + x] > 0).astype(float)
                lo, hi = cluster_ci(g, correct, 'donor_id')
                summaries.append(dict(**base, endpoint=x, accuracy=correct.mean(), lo=lo, hi=hi,
                                      median_abs=np.median(abs(g[x])), median_aligned=g['aligned_' + x].median()))
            for name, values in [('accuracy_Ebg_minus_Eref', (g.aligned_E_bg > 0).astype(float) - (g.aligned_E_ref > 0).astype(float)),
                                 ('accuracy_D11_minus_Eref', (g.aligned_D11 > 0).astype(float) - (g.aligned_E_ref > 0).astype(float)),
                                 ('accuracy_D11_minus_Ebg', (g.aligned_D11 > 0).astype(float) - (g.aligned_E_bg > 0).astype(float)),
                                 ('aligned_interaction', g.aligned_I), ('aligned_background', g.aligned_B)]:
                for cluster in ['donor_id', 'gene_id', 'reference_query_id']:
                    lo, hi = cluster_ci(g, values, cluster)
                    effects.append(dict(**base, metric=name, cluster=cluster, mean=np.mean(values), lo=lo, hi=hi))
            for cutoff in [0., .005, .01, .02]:
                h = g[g.aligned_E_ref > cutoff]
                bad = h[h.aligned_D11 <= 0]
                conditional.append(dict(**base, reference_aligned_min=cutoff, n_ref_correct=len(h), n_full_wrong=len(bad),
                    n_target_reversed=int((bad.aligned_E_bg <= 0).sum()),
                    n_target_correct_but_background_overrides=int((bad.aligned_E_bg > 0).sum()),
                    n_ref_correct_target_smaller=int((h.aligned_E_bg < h.aligned_E_ref).sum()),
                    median_interaction=h.aligned_I.median()))
            for refok in [False, True]:
                for bgok in [False, True]:
                    for fullok in [False, True]:
                        n = ((g.aligned_E_ref.gt(0) == refok) & (g.aligned_E_bg.gt(0) == bgok) & (g.aligned_D11.gt(0) == fullok)).sum()
                        transitions.append(dict(**base, ref_correct=refok, target_bg_correct=bgok, full_correct=fullok, count=int(n)))
    summary = pd.DataFrame(summaries)
    summary.to_csv(OUT / 'summary.tsv', sep='\t', index=False)
    pd.DataFrame(effects).to_csv(OUT / 'paired_differences.tsv', sep='\t', index=False)
    pd.DataFrame(transitions).to_csv(OUT / 'direction_transitions.tsv', sep='\t', index=False)
    pd.DataFrame(conditional).to_csv(OUT / 'conditional_failure_diagnostics.tsv', sep='\t', index=False)
    retention = []
    for model, g in d.groupby('model'):
        retention.append(dict(model=model, n=len(g), pearson=g.E_ref.corr(g.E_bg),
            spearman=g.E_ref.corr(g.E_bg, method='spearman'), median_abs_interaction=g.I.abs().median(),
            median_abs_background=g.B.abs().median(), fraction_background_larger_than_target=(g.B.abs()>g.E_bg.abs()).mean(),
            ref_correct_full_wrong=int(((g.aligned_E_ref>0)&(g.aligned_D11<=0)).sum()),
            ref_wrong_full_correct=int(((g.aligned_E_ref<=0)&(g.aligned_D11>0)).sum())))
    pd.DataFrame(retention).to_csv(OUT / 'effect_retention.tsv', sep='\t', index=False)
    audit = dict(n_frozen_targets=len(t), n_single_targets=len(singles), n_multiple_targets=int((t.n_het_signals > 1).sum()),
                 n_common_complete=len(common), n_genes=common.gene_id.nunique(), n_donors=common.donor_id.nunique(),
                 multiple_target_note='Reference joint V missing; never sum single-variant effects.',
                 bootstrap='2000 cluster resamples, seed 20261014; row-weighted estimand; CIs are not multiple-testing adjusted.',
                 zero_direction='Exact zero counted as not correct; no effect-size filtering in primary cohort.',
                 source=str(SOURCE.relative_to(ROOT)))
    (OUT / 'audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    # Exploratory plot; existing manuscript figures remain unchanged.
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
    labels = ['Target on\nreference', 'Target on\npersonal background', 'Full\nhaplotypes']
    for ax, model in zip(axes, MODELS):
        s = summary[(summary.subset == 'union') & (summary.model == model)].set_index('endpoint').loc[['E_ref', 'E_bg', 'D11']]
        y = s.accuracy.to_numpy() * 100
        ax.errorbar(range(3), y, yerr=np.array([s.accuracy-s.lo, s.hi-s.accuracy])*100, fmt='o-', capsize=4, color='#3878B8')
        ax.axhline(50, ls='--', color='gray', lw=.8)
        ax.set_xticks(range(3), labels, fontsize=9)
        ax.set_title({'alphagenome':'AlphaGenome', 'borzoi':'Borzoi', 'enformer':'Enformer'}[model])
        ax.set_xlim(-.3, 2.3)
        ax.set_ylim(40, 85)
        for x, yy in enumerate(y):
            ax.annotate(f'{yy:.1f}%', (x, yy), xytext=(0, 12), textcoords='offset points', ha='center', fontsize=9)
        ax.spines[['top', 'right']].set_visible(False)
    axes[0].set_ylabel('Direction accuracy (%)')
    fig.tight_layout()
    fig.savefig(OUT / 'direction_2x2.pdf', bbox_inches='tight', pad_inches=.2)
    fig.savefig(OUT / 'direction_2x2.png', dpi=180, bbox_inches='tight', pad_inches=.2)
    print(json.dumps(audit, indent=2))
    print(summary[summary.subset == 'union'].to_string(index=False))
    print(pd.DataFrame(conditional).query('subset == "union" and reference_aligned_min == 0').to_string(index=False))


if __name__ == '__main__':
    main()
