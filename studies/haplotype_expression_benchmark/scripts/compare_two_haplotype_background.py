"""Compare Fig. 2d background definitions on its unchanged matched observations."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[1]
runs = root / 'runs'
out = runs / 'two_haplotype_background_2026-10-16'
out.mkdir(exist_ok=True)
keys = ['model', 'sample_id', 'gene_id', 'tissue', 'reference_query_id']
t = pd.read_csv(runs / 'matched_bgcontrols_2026-10-14/targets.tsv.gz', sep='\t')
b = pd.read_csv(runs / 'target_hap_background_2026-10-14/observations.tsv.gz', sep='\t')
assert not t.duplicated(keys).any() and not b.duplicated(keys).any()
z = t[keys + ['ratio']].rename(columns={'ratio': 'individual_ratio'}).merge(b, on=keys, validate='one_to_one')
assert (z.groupby('model').size() == 485).all()
assert np.allclose(z.B, z.contrast_after)
assert np.allclose(abs(z.E_ref), abs(z.target_lfc))
z['two_haplotype_ratio'] = abs(z.E_ref) / abs(z.B)
z['single_haplotype_ratio'] = z['ratio']
z.to_csv(out / 'observations.tsv.gz', sep='\t', index=False)
rows = []
for model, g in z.groupby('model'):
    for name in ['individual', 'single_haplotype', 'two_haplotype']:
        x = g[name + '_ratio']
        rows.append(dict(model=model, background=name, n=len(g), median_ratio=x.median(), q25=x.quantile(.25), q75=x.quantile(.75), target_larger_pct=100*(x>1).mean(), nonfinite=int((~np.isfinite(x)).sum()), zero_ratio=int((x==0).sum())))
s = pd.DataFrame(rows)
s.to_csv(out / 'summary.tsv', sep='\t', index=False)
print(s.to_string(index=False))
print('\nAmplitude checks (absolute log2FC):')
for model, g in z.groupby('model'):
    print(model, 'target', abs(g.E_ref).median(), 'single background', abs(g.background_lfc).median(), 'two background', abs(g.B).median(), 'two smaller than single pct', 100*(abs(g.B)<abs(g.background_lfc)).mean())
(out / 'README.txt').write_text('Same 485 observations per model as Fig. 2d. Individual ratio reuses GPU-matched target/control values. Single- and two-haplotype ratios use CPU-matched reference target effects. Two-haplotype denominator is abs(B)=abs(contrast_after), the H1/H2 contrast after target removal, as used in Fig. 2e. No ratio pseudocount, trimming, or exclusions. Ratios are summarized per observation, not ratios of medians. No figure or manuscript modified.\n')
