"""Inventory existing public SR totals and candidate genes for a larger SR-only pilot."""
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from .cohort_direct_evaluate import S, read


def main():
    out = S / 'runs/sr_expansion_feasibility_2026-10-13'
    out.mkdir(parents=True, exist_ok=True)
    gct = Path('/private/tmp/hapbench_gtex_v8_gene_reads.gct.gz')
    attributes = Path('/private/tmp/hapbench_gtex_v8_sample_attributes.txt')
    with gzip.open(gct, 'rt') as handle:
        assert handle.readline().strip() == '#1.2'
        n_genes, n_samples = map(int, handle.readline().split())
        sample_ids = handle.readline().strip().split('\t')[2:]
    assert len(sample_ids) == n_samples
    samples = read(attributes)
    samples = samples[samples.SAMPID.isin(sample_ids)].copy()
    samples['donor_id'] = samples.SAMPID.str.split('-').str[:2].str.join('-')
    samples = samples[~samples.SMTSD.str.startswith('Cells -', na=False)]
    predictions = read(S / 'runs/four_model_predictions_2026-10-13/predictions.tsv.gz')
    predictions = predictions[predictions.qc_status.eq('complete') & predictions.donor_id.ne('GTEX-WY7C')]
    samples['existing_prediction_donor'] = samples.donor_id.isin(predictions.donor_id)
    samples['excluded_WY7C'] = samples.donor_id.eq('GTEX-WY7C')
    inventory = samples.groupby('SMTSD').agg(total_samples=('SAMPID', 'size'),
        total_donors=('donor_id', 'nunique'), samples_existing_donor=('existing_prediction_donor', 'sum'),
        excluded_WY7C=('excluded_WY7C', 'sum'))
    inventory.sort_values('total_donors', ascending=False).to_csv(out / 'public_sr_tissue_inventory.tsv', sep='\t')
    names = []
    with gzip.open(S.parents[2] / 'sc_ase/reference/genes.gtf.gz', 'rt') as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip().split('\t')
            if fields[2] == 'gene':
                a = dict(re.findall(r'(\w+) "([^"]*)"', fields[8]))
                names.append((a['gene_id'].split('.')[0], a.get('gene_name')))
    names = pd.DataFrame(names, columns=['gene_id', 'Gene']).drop_duplicates()
    names = names[~names.gene_id.duplicated(False) & ~names.Gene.duplicated(False)]
    h2 = read(S / 'metadata/external_cis_h2/mesc_gtex_v8/cis_h2_13_tissues.tsv.gz')
    h2 = h2[~h2.ambiguous_gene_symbol & np.isfinite(h2.h2cis)].merge(names, on='Gene', validate='many_to_one')
    reports, candidates, manifests = [], [], []
    for tissue, label in [('Muscle-Skeletal', 'Muscle - Skeletal'), ('Lung', 'Lung')]:
        ss = samples[samples.SMTSD.eq(label) & ~samples.excluded_WY7C].copy()
        assert ss.donor_id.is_unique
        manifests.append(ss[['SAMPID', 'donor_id', 'SMTSD', 'existing_prediction_donor']])
        hh = h2[h2.tissue.eq(tissue)].copy()
        for model in ['alphagenome', 'borzoi', 'enformer', 'predixcan']:
            pp = predictions[predictions.model.eq(model) & predictions.tissue.eq(tissue)]
            hh[f'has_{model}_tissue_prediction'] = hh.gene_id.isin(pp.gene_id)
            reports.append(dict(tissue=tissue, model=model, public_SR_donors=ss.donor_id.nunique(),
                SR_donors_in_existing_any_tissue_predictions=int(ss.existing_prediction_donor.sum()),
                existing_tissue_prediction_donors=pp.donor_id.nunique(),
                genes_with_tissue_prediction_and_h2=int(hh[f'has_{model}_tissue_prediction'].sum())))
        hh['candidate_AG_Enformer'] = hh.has_alphagenome_tissue_prediction & hh.has_enformer_tissue_prediction
        hh['candidate_four_models'] = hh[[f'has_{m}_tissue_prediction' for m in ['alphagenome','borzoi','enformer','predixcan']]].all(axis=1)
        candidates.append(hh)
    pd.concat(manifests).to_csv(out / 'pilot_SR_sample_manifest.tsv', sep='\t', index=False)
    genes = pd.concat(candidates)
    genes.to_csv(out / 'pilot_gene_candidates.tsv', sep='\t', index=False)
    report = pd.DataFrame(reports)
    report.to_csv(out / 'pilot_summary.tsv', sep='\t', index=False)
    (out / 'run.json').write_text(json.dumps(dict(expression_matrix=str(gct), sample_attributes=str(attributes),
        scope='Inventory and candidate preparation only. No new donor predictions or expanded SR R computed.',
        sample_selection='Muscle and lung; exclude cell lines and WY7C; one public total-expression sample per donor/tissue.',
        genes='Unique annotation symbol and external h2 matches, with existing complete predictions for the same tissue; no h2 magnitude, ASE or model-performance selection.',
        missing='Expanded phASER counts, per-gene eligible donor counts, phased WGS availability, and new donor/tissue-specific haplotype predictions must be joined before evaluation.',
        note='Public total-expression sample counts are upper bounds on ASE+WGS+prediction-complete donors. Existing donors at other tissues also need the correct tissue head and verification of sequence/window reuse.'
    ), indent=2)+'\n')
    print(report.to_string(index=False))
    print(genes.groupby('tissue')[['candidate_AG_Enformer', 'candidate_four_models']].sum().to_string())


if __name__ == '__main__':
    main()
