"""One random WGS hap per donor, matched average/haplotype/contrast analysis.

Run from study root: python3 -m hapbench.random_single_haplotype
"""
from pathlib import Path
import json
import hashlib
import argparse
import numpy as np
import pandas as pd
from .cohort_direct_evaluate import corr

S = Path(__file__).resolve().parents[1]
MODELS = ['alphagenome', 'borzoi', 'enformer', 'predixcan']
SEED, REPEATS = 20261013, 500


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', type=Path, default=S / 'runs/cohort_gene_phasability_2026-10-13')
    parser.add_argument('--out', type=Path, default=S / 'runs/random_single_haplotype_2026-10-13')
    parser.add_argument('--heldout', action='store_true')
    args = parser.parse_args()
    source, out = args.source, args.out
    out.mkdir(parents=True, exist_ok=True)
    frames = {m: pd.read_csv(source / f'{m}_paired_rows.tsv.gz', sep='\t')
              for m in MODELS}
    keys = ['sample_id', 'gene_id']
    common = set.intersection(*(set(map(tuple, d[keys].values)) for d in frames.values()))
    common = pd.DataFrame(sorted(common), columns=keys)
    for m, d in frames.items():
        d = d.merge(common, on=keys, validate='one_to_one')
        d = d[d.groupby(['gene_id', 'tissue']).donor_id.transform('nunique') >= 2]
        frames[m] = d.sort_values(['gene_id', 'tissue', 'donor_id']).reset_index(drop=True)
    d = frames[MODELS[0]]
    genes = d.gene_id.unique()
    gene_codes = pd.factorize(d.gene_id, sort=False)[0]
    tissue_codes = pd.factorize(pd.MultiIndex.from_frame(d[['gene_id', 'tissue']]), sort=False)[0]
    gene_starts = np.r_[0, np.flatnonzero(np.diff(gene_codes)) + 1]
    tissue_starts = np.r_[0, np.flatnonzero(np.diff(tissue_codes)) + 1]
    tissue_sizes = np.diff(np.r_[tissue_starts, len(d)])
    info = d.groupby('gene_id', sort=False).agg(n_rows=('sample_id','size'),
        n_tissues=('tissue','nunique'), n_donors=('donor_id','nunique'),
        stratum=('stratum','first'), median_phasability=('median_phasability','first'))
    info['dimensions'] = info.n_rows - info.n_tissues
    donors = sorted(d.donor_id.unique())
    donor_codes = pd.Categorical(d.donor_id, categories=donors).codes
    selection = np.random.default_rng(SEED).integers(0, 2, (len(donors), REPEATS))
    # The same donor choice is used at every gene/tissue/model/platform.
    pick_h1 = selection[donor_codes] == 0
    choices = pd.DataFrame(selection.T + 1, columns=donors)
    choices.index.name = 'draw'
    choices.to_csv(out / 'donor_haplotype_choices.tsv.gz', sep='\t')

    def center(x):
        means = np.add.reduceat(x, tissue_starts, axis=0) / tissue_sizes[:, None]
        z = x - means[tissue_codes]
        scale = np.maximum.reduceat(np.abs(x), tissue_starts, axis=0)[tissue_codes]
        z[np.abs(z) <= 64 * np.finfo(float).eps * scale] = 0
        return z

    def correlations(x, y):
        xx = np.add.reduceat(x*x, gene_starts, axis=0)
        yy = np.add.reduceat(y*y, gene_starts, axis=0)
        xy = np.add.reduceat(x*y, gene_starts, axis=0)
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.clip(xy/np.sqrt(xx*yy), -1, 1)

    observed = {}
    for platform, a, contrast in [('LR', 'LR_average', 'baseline'), ('SR', 'SR_average', 'SR')]:
        # Existing contrast includes Jeffreys pseudocount .5: fraction=(H1+.5)/(depth+1).
        total_cpm = 2*np.expm1(np.log(2)*d[a].to_numpy())
        fraction = 1/(1+np.exp2(-d[contrast].to_numpy()))
        h1 = np.log2(1 + total_cpm*fraction)
        h2 = np.log2(1 + total_cpm*(1-fraction))
        observed[platform] = center(np.where(pick_h1, h1[:,None], h2[:,None]))

    result = {}
    eligible = info.dimensions.to_numpy() >= 2
    fingerprints = {}
    for m, v in frames.items():
        assert v[keys+['donor_id','tissue']].equals(d[keys+['donor_id','tissue']])
        assert np.allclose(v[['LR_average','SR_average','baseline','SR']],
                           d[['LR_average','SR_average','baseline','SR']])
        av = v.predicted_average.to_numpy()
        dc = v.predicted_contrast.to_numpy()
        if m == 'predixcan':
            h1, h2 = av + dc/2, av - dc/2
        else:
            # Recover raw hap predictions exactly from adapter A and D, including epsilon.
            total = 2*np.expm1(np.log(2)*av)
            frac = 1/(1+np.exp2(-dc))
            raw1 = (total+2e-6)*frac-1e-6
            raw2 = (total+2e-6)*(1-frac)-1e-6
            assert min(raw1.min(), raw2.min()) > -1e-7
            assert np.allclose(np.log2(1+(raw1+raw2)/2), av)
            assert np.allclose(np.log2((raw1+1e-6)/(raw2+1e-6)), dc, atol=1e-8)
            h1, h2 = np.log2(1+np.maximum(raw1,0)), np.log2(1+np.maximum(raw2,0))
        pred = center(np.where(pick_h1, h1[:,None], h2[:,None]))
        a = corr(v, ['LR_average','SR_average'], 'predicted_average').reindex(genes)
        c = corr(v, ['baseline','SR'], 'predicted_contrast').reindex(genes)
        for platform, ac, cc in [('LR','LR_average','baseline'), ('SR','SR_average','SR')]:
            r = correlations(observed[platform], pred)
            # Verify vectorized centering/correlation against the existing evaluator.
            check = v.copy()
            check['chosen_pred'] = np.where(pick_h1[:,0],h1,h2)
            check['chosen_observed_centered'] = observed[platform][:,0]
            expected = corr(check, ['chosen_observed_centered'], 'chosen_pred').reindex(genes)
            assert np.allclose(r[:,0], expected.chosen_observed_centered, equal_nan=True, atol=1e-10)
            result[m,platform] = dict(average=a[ac].to_numpy(), contrast=c[cc].to_numpy(), haplotype=r)
            eligible &= np.isfinite(a[ac].to_numpy()) & np.isfinite(c[cc].to_numpy()) & np.isfinite(r).all(axis=1)
        fingerprints[m] = hashlib.sha256((source/f'{m}_paired_rows.tsv.gz').read_bytes()).hexdigest()
        print('computed', m, flush=True)

    info['retained_all_endpoints_models_draws'] = eligible
    info.to_csv(out/'gene_eligibility.tsv', sep='\t')
    pd.DataFrame(d[keys+['donor_id','tissue']]).assign(gene_retained=eligible[gene_codes]).to_csv(
        out/'matched_rows.tsv.gz', sep='\t', index=False)
    summary, draws, per_gene = [], [], []
    for (m,platform), vals in result.items():
        g = info.loc[eligible].copy()
        g['model'], g['platform'] = m, platform
        g['r_average'] = vals['average'][eligible]
        g['r_contrast'] = vals['contrast'][eligible]
        h = vals['haplotype'][eligible]
        g['r_haplotype_draw0'] = h[:,0]
        g['r_haplotype_mean_over_draws'] = h.mean(axis=1)
        g['r_haplotype_draw_sd'] = h.std(axis=1, ddof=1)
        g['r_haplotype_draw_q025'],g['r_haplotype_draw_q975'] = np.quantile(h,[.025,.975],axis=1)
        per_gene.append(g.reset_index())
        np.savez_compressed(out/f'{m}_{platform}_haplotype_correlations.npz',gene_id=genes[eligible],r=h)
        for stratum in ['all','<=50%','>50%']:
            mask = eligible & ((info.stratum.to_numpy()==stratum) if stratum!='all' else True)
            if not mask.any():
                continue
            for endpoint, rs in vals.items():
                values = rs[mask]
                med = np.median(values,axis=0)
                mean = np.mean(values,axis=0)
                rec=dict(model=m,platform=platform,stratum=stratum,endpoint=endpoint,n_genes=int(mask.sum()),
                    median_r=float(np.mean(med)),mean_r=float(np.mean(mean)),
                    median_r_draw_q025=float(np.quantile(med,.025)),
                    median_r_draw_q975=float(np.quantile(med,.975)),
                    mean_r_draw_q025=float(np.quantile(mean,.025)),
                    mean_r_draw_q975=float(np.quantile(mean,.975)))
                summary.append(rec)
                if endpoint=='haplotype':
                    for j in range(REPEATS):
                        draws.append(dict(model=m,platform=platform,stratum=stratum,draw=j,
                            median_r=med[j],mean_r=mean[j],
                            mean_H_minus_A=np.mean(values[:,j]-vals['average'][mask]),
                            mean_D_minus_H=np.mean(vals['contrast'][mask]-values[:,j])))
    pd.DataFrame(summary).to_csv(out/'summary.tsv',sep='\t',index=False)
    pd.DataFrame(draws).to_csv(out/'draw_summary.tsv.gz',sep='\t',index=False)
    pd.concat(per_gene,ignore_index=True).to_csv(out/'gene_metrics.tsv.gz',sep='\t',index=False)
    meta=dict(seed=SEED,repeats=REPEATS,input_common_rows=len(common),
        rows_after_singleton_removal=len(d),retained_rows=int(eligible[gene_codes].sum()),
        retained_genes=int(eligible.sum()),donors=len(donors),
        selection='One random WGS hap per donor, shared across genes/tissues/models/platforms; 500 draws are sensitivity runs, not independent samples.',
        measurement='single hap: log2(1+total_CPM*(n_H+.5)/(n_H1+n_H2+1)); total from existing full-gene normalization, LR baseline and unchanged SR.',
        models='DNA: reconstructed raw hap from existing A/D then log2(1+raw); PrediXcan: signed A +/- D/2.',
        selection_filters='Four-model common existing Fig1 eligible rows, including all-stage LR depth filter; >=2 within-tissue dimensions, finite all endpoints/platforms/models/draws.',
        centering='Gene x tissue across selected donors, mean zero without SD scaling; recomputed each draw.',
        intervals='2.5-97.5% random-hap-selection ranges, NOT confidence intervals or donor bootstrap.',
        limitations=['hap RNA expression is estimated by allocating total using informative-read fraction',
            'average/hap use log1p expression; contrast retains existing pseudocount log ratio; not a same-scale orthogonal decomposition',
            ('PrediXcan-style elastic net excludes all 46 roster donors; constant predictions have undefined correlation and are reported in eligibility, not assigned zero r.' if args.heldout else 'PrediXcan existing public weights retain training-overlap caveat')],input_sha256=fingerprints)
    (out/'run.json').write_text(json.dumps(meta,indent=2)+'\n')
    report=['# Random single-haplotype analysis','',
        f'{int(eligible.sum())} fixed genes; {int(eligible[gene_codes].sum())} retained rows; {len(donors)} donors; {REPEATS} draws; seed {SEED}.',
        'All models/platforms/endpoints share rows and genes. Haplotype intervals describe choice sensitivity, not sampling confidence.',
        'Single-hap expression is total CPM allocated using the existing Jeffreys-smoothed allele fraction; representativeness of informative reads is assumed.',
        '', '| Platform | Model | Stratum | Genes | Average | Random hap (selection range) | Contrast |',
        '|---|---|---|---:|---:|---:|---:|']
    tab=pd.DataFrame(summary)
    for (platform,m,stratum),v in tab.groupby(['platform','model','stratum'],sort=False):
        q=v.set_index('endpoint');h=q.loc['haplotype']
        report.append(f"| {platform} | {m} | {stratum} | {int(h.n_genes)} | {q.loc['average','median_r']:.4f} | {h.median_r:.4f} ({h.median_r_draw_q025:.4f}–{h.median_r_draw_q975:.4f}) | {q.loc['contrast','median_r']:.4f} |")
    report.extend(['','Numbers are median per-gene Pearson correlations; the hap number averages those medians over draws. Mean correlations and paired differences are also saved.',
        'No significance test treats repeated draws as independent. Existing Fig1 was not overwritten.',
        'Reproduce: `python3 -m hapbench.random_single_haplotype` from study root.'])
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    print('\n'.join(report),flush=True)


if __name__ == '__main__':
    main()
