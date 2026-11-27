"""Prepare distance-matched QTL candidates; finalize only with observed donor genotypes.

prepare requires pyarrow; finalize uses only the standard library.
No model predictions or expression effect sizes enter matching.
"""
import argparse
import csv
import gzip
import hashlib
import json
from collections import defaultdict, Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KEY = ['sample_id', 'donor_id', 'gene_id', 'tissue', 'variant_id']
QKEY = ['donor_id', 'chrom', 'pos1', 'ref', 'alt', 'variant_id']


def read(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(path, rows, fields):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'wt') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(rows)


def candidate_rule(target_pos, control_pos, tss, target_af, control_af):
    td, cd = target_pos-tss, control_pos-tss
    if (td > 0)-(td < 0) != (cd > 0)-(cd < 0):
        return False
    tol = 1000 if abs(td) <= 5000 else .2*abs(td)
    return abs(abs(td)-abs(cd)) <= tol and abs(min(target_af, 1-target_af)-min(control_af, 1-control_af)) <= .05


def prepare(args):
    import pyarrow.parquet as pq
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    targets = read(ROOT/'config/finemap_ablation/reference_target_links.tsv')
    windows = read(ROOT/'results_transfer/2026-10-13_finemap_wgs/finemap_wgs_2026-10-13/candidate_model_windows.tsv')
    wm = {(r['gene_id'],r['tissue'],r['variant_id']):r for r in windows}
    tm = {r['tissue']:r['predictdb_tissue'] for r in read(ROOT/'config/predixcan_tissue_map.tsv')}
    pools, sources = {}, []
    for tissue in sorted({t['tissue'] for t in targets}):
        path = Path(args.susie_dir)/(tm[tissue]+'.v10.eQTLs.SuSiE_summary.parquet')
        rows = pq.read_table(path, columns=['phenotype_id','variant_id','pip','af']).to_pylist()
        wanted = {t['gene_id'] for t in targets if t['tissue']==tissue}
        # Summary records are explicitly assessed variants; absent variants are never assigned PIP=0.
        seen = {}
        for r in rows:
            gene = r['phenotype_id'].split('.')[0]
            if gene not in wanted: continue
            k = (gene,r['variant_id'])
            if k not in seen or r['pip']>seen[k]['pip']: seen[k]=r
        by_gene = defaultdict(list)
        for (gene,vid),r in seen.items():
            if r['pip'] is None or not 0<=r['pip']<=.01 or r['af'] is None or not 0<r['af']<1: continue
            chrom,pos,ref,alt,build = vid.split('_')
            if build!='b38' or len(ref)!=1 or len(alt)!=1 or ref not in 'ACGT' or alt not in 'ACGT' or ref==alt: continue
            by_gene[gene].append(dict(variant_id=vid,chrom=chrom,pos1=int(pos),ref=ref,alt=alt,pip=r['pip'],af=r['af']))
        pools[tissue]=by_gene
        sources.append(dict(path=str(path),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    pairs, queries, audit = [], {}, []
    for i,t in enumerate(targets):
        w=wm[(t['gene_id'],t['tissue'],t['variant_id'])]
        tss=int(w['tss1']);tp=int(t['pos1']);af=float(w['af'])
        start=max(int(w[m+'_window_start']) for m in ['alphagenome','borzoi','enformer'])
        end=min(int(w[m+'_window_end']) for m in ['alphagenome','borzoi','enformer'])
        assert start<=tp-1<end
        target_id=f'target_{i:04d}'
        base=dict(target_id=target_id,**{k:t[k] for k in KEY},target_pos1=tp,tss1=tss,target_distance=abs(tp-tss),target_af=af,
                  target_pip=t['pip'],common_window_start=start,common_window_end=end)
        n=0
        for c in pools[t['tissue']][t['gene_id']]:
            if c['chrom']!=t['chrom'] or c['pos1']==tp or not start<=c['pos1']-1<end: continue
            if not candidate_rule(tp,c['pos1'],tss,af,c['af']): continue
            row=dict(base,**{'control_'+k:v for k,v in c.items()},control_distance=abs(c['pos1']-tss),
                     distance_difference=abs(abs(c['pos1']-tss)-abs(tp-tss)),
                     maf_difference=abs(min(af,1-af)-min(c['af'],1-c['af'])))
            pairs.append(row);n+=1
            q=dict(donor_id=t['donor_id'],**{k:c[k] for k in QKEY if k!='donor_id'})
            queries[tuple(str(q[k]) for k in QKEY)]=q
        audit.append(dict(base,n_candidates_before_wgs=n,status='pending_wgs' if n else 'no_qtl_match'))
    assert len(targets)==994
    assert pairs
    write(out/'candidate_pairs.tsv.gz',pairs,list(pairs[0]))
    write(out/'wgs_query.tsv',sorted(queries.values(),key=lambda q:(q['donor_id'],q['chrom'],q['pos1'])),QKEY)
    write(out/'target_audit_before_wgs.tsv',audit,list(audit[0]))
    manifest=dict(n_target_associations=len(targets),n_target_observations=len({tuple(t[k] for k in KEY[:-1]) for t in targets}),
        n_candidates=len(pairs),n_wgs_queries=len(queries),n_targets_with_candidates=sum(x['n_candidates_before_wgs']>0 for x in audit),
        rules=dict(control_pip_max=.01,maf_absolute_difference_max=.05,same_tss_side=True,
                   distance='target <=5kb: +/-1kb; otherwise +/-20% of target distance',max_controls=5,
                   ranking='absolute distance mismatch, MAF mismatch, variant_id',reuse='allowed across targets; unique within target'),
        missing='No matching candidate or no donor heterozygote remains explicit; no automatic relaxation.',
        scope='Only explicitly present low-PIP summary records; not all variants tested by GTEx are necessarily in these summary files.',
        sources=sources)
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({k:v for k,v in manifest.items() if k!='sources'},indent=2))


def finalize(args):
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    source=Path(args.candidates)
    pairs=read(source/'candidate_pairs.tsv.gz');audit=read(source/'target_audit_before_wgs.tsv')
    genotypes=read(args.genotypes); gm={tuple(g[k] for k in QKEY):g for g in genotypes}
    assert len(gm)==len(genotypes), 'Duplicate genotype keys'
    eligible=defaultdict(list); status=Counter()
    for p in pairs:
        k=(p['donor_id'],p['control_chrom'],p['control_pos1'],p['control_ref'],p['control_alt'],p['control_variant_id'])
        g=gm.get(k)
        if g is None: raise ValueError('Incomplete WGS query output: '+str(k))
        status[g['status']]+=1
        if g['status']!='phased_heterozygous' or g['GT'] not in ['0|1','1|0']: continue
        if g['record_filter'] not in ['PASS','.','']: continue
        eligible[p['target_id']].append(dict(p,control_GT=g['GT'],control_alt_haplotype=g['alt_haplotype']))
    selected=[]
    for a in audit:
        rows=sorted(eligible[a['target_id']],key=lambda p:(float(p['distance_difference']),float(p['maf_difference']),p['control_variant_id']))
        a['n_eligible_heterozygotes']=len(rows);a['n_selected']=min(5,len(rows))
        a['status']='matched' if rows else ('no_qtl_match' if int(a['n_candidates_before_wgs'])==0 else 'no_eligible_donor_het')
        for rank,p in enumerate(rows[:5],1): selected.append(dict(p,match_rank=rank))
    fields=list(pairs[0])+['control_GT','control_alt_haplotype','match_rank']
    write(out/'matched_controls.tsv',selected,fields)
    write(out/'target_audit.tsv',audit,list(audit[0]))
    report=dict(n_targets=len(audit),n_matched_targets=sum(a['n_selected']>0 for a in audit),n_pairs=len(selected),
        controls_per_target=dict(Counter(a['n_selected'] for a in audit)),candidate_genotype_status=dict(status),
        genotypes_sha256=hashlib.sha256(Path(args.genotypes).read_bytes()).hexdigest())
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    s=sub.add_parser('prepare');s.add_argument('--susie-dir',required=True);s.add_argument('--out',required=True)
    s=sub.add_parser('finalize');s.add_argument('--candidates',required=True);s.add_argument('--genotypes',required=True);s.add_argument('--out',required=True)
    a=p.parse_args();(prepare if a.command=='prepare' else finalize)(a)
