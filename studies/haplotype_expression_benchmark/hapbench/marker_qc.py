"""Staged marker QC using the production log-likelihood haplotagger.

No model/SR labels; at most one LOSO mask. Evidence stays on disk between genes.
"""
from collections import Counter
import csv
import gzip
import json
import math
import sqlite3
import time
from .wgs_haplotag import call_haplotype, fingerprint

PARAMS = dict(homopolymer_min=4, deletion_fraction_min=.15, marker_coverage_min=20,
              loso_delta_min=.15, initial_supported_snps_min=3,
              remaining_supported_snps_min=2, remaining_assignable_min=20)


def homopolymer_at(left, allele, right):
    n=1
    for b in reversed(left):
        if b!=allele:break
        n+=1
    for b in right:
        if b!=allele:break
        n+=1
    return n


def summarize(reads, masked, min_log_odds, min_agreement):
    counts=Counter();supported=set();phases=set()
    for name,obs in reads:
        kept=[(h,q,ps) for pos,h,q,ps in obs if pos not in masked]
        supported.update(pos for pos,h,q,ps in obs if pos not in masked)
        call=call_haplotype(kept,min_log_odds,min_agreement)
        counts[call['haplotype']]+=1
        if call['haplotype']!='unassigned':phases.add(call['phase_set'])
    n=counts['H1']+counts['H2']
    resolved=len(phases)<=1
    return dict(H1=counts['H1'],H2=counts['H2'],unassigned=counts['unassigned'],
                p=counts['H1']/n if n and resolved else None,
                assignable=n,supported=len(supported),n_phase_sets=len(phases),
                phase_set=next(iter(phases)) if len(phases)==1 else '',resolved=resolved)


def analyze_gene(reads, stats, min_log_odds, min_agreement):
    base=summarize(reads,set(),min_log_odds,min_agreement)
    masked={pos for pos,c in stats.items() if c['coverage']>=PARAMS['marker_coverage_min']
            and c['homopolymer']>=PARAMS['homopolymer_min']
            and c['deletions']/c['coverage']>=PARAMS['deletion_fraction_min']}
    hp=summarize(reads,masked,min_log_odds,min_agreement)
    supported={pos for name,obs in reads for pos,h,q,ps in obs if pos not in masked}
    # Never compare proportions across unrelated PS blocks, even if masking hides a block.
    phases={ps for name,obs in reads for pos,h,q,ps in obs}
    trials=[]
    for pos in sorted(supported):
        v=summarize(reads,masked|{pos},min_log_odds,min_agreement)
        reasons=[]
        if len(phases)>1:reasons.append('multiple_phase_sets')
        if len(supported)<3:reasons.append('initial_supported_snps<3')
        if v['supported']<2:reasons.append('remaining_supported_snps<2')
        if v['assignable']<20:reasons.append('remaining_assignable<20')
        delta=abs(v['p']-hp['p']) if v['p'] is not None and hp['p'] is not None and len(phases)<=1 else None
        if delta is None:reasons.append('undefined_proportion')
        trials.append(dict(pos_0based=pos,p_before=hp['p'],p_after=v['p'],delta=delta,
                           H1_after=v['H1'],H2_after=v['H2'],assignable_after=v['assignable'],
                           remaining_supported=v['supported'],eligible=not reasons,reason=';'.join(reasons)))
    influential=[v['pos_0based'] for v in trials if v['eligible'] and v['delta']>=.15]
    eligible=[v for v in trials if v['eligible']]
    status=('multiple_phase_sets' if len(phases)>1 else 'insufficient_evidence' if not eligible else
            'single_influential' if len(influential)==1 else 'multiple_influential' if len(influential)>1 else 'none')
    chosen=set(influential) if status=='single_influential' else set()
    final=summarize(reads,masked|chosen,min_log_odds,min_agreement)
    post=[]
    if chosen:
        for pos in supported-chosen:
            v=summarize(reads,masked|chosen|{pos},min_log_odds,min_agreement)
            if v['assignable']>=20 and v['p'] is not None:post.append(abs(v['p']-final['p']))
    return dict(stages={'baseline':base,'marker_qc':hp,'loso_015':final},hp_mask=masked,
                loso_mask=chosen,status=status,trials=trials,post_mask_max_delta=max(post) if post else None)


def write_table(path,rows,fields):
    with open(path,'w') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)


def run_qc(out,baseline_rows,marker_stats,min_log_odds,min_agreement):
    started=time.time();dest=out/'marker_qc';dest.mkdir(exist_ok=False)
    params=dict(PARAMS,min_log_odds=min_log_odds,min_weighted_agreement=min_agreement,
                algorithm='production call_haplotype, capped baseQ log likelihood, fixed equal prior',
                code_sha256=fingerprint(__file__),status='running')
    (dest/'run.json').write_text(json.dumps(params,indent=2)+'\n')
    db=sqlite3.connect(out/'seen_reads.sqlite');versions=[];markers=[];trials=[];status_counts=Counter()
    by_gene={}
    for (gid,chrom,pos),c in marker_stats.items():by_gene.setdefault(gid,{})[pos]=c
    tagfile=gzip.open(dest/'read_haplotags.tsv.gz','wt');tw=csv.writer(tagfile,delimiter='\t')
    tw.writerow(['gene_id','qname','baseline','marker_qc','loso_015'])
    for original in baseline_rows:
        gid=original['gene_id']
        reads=[(name,json.loads(obs)) for name,obs in db.execute('SELECT qname,observations FROM evidence WHERE gene=?',(gid,))]
        assert len(reads)==original['n_total'],gid
        result=analyze_gene(reads,by_gene.get(gid,{}),min_log_odds,min_agreement)
        b=result['stages']['baseline']
        assert b['assignable']==original['n_tagged_any_phase'],gid
        assert b['unassigned']==original['n_hap_unassigned'],gid
        if original['n_H1']!='':assert b['H1']==original['n_H1'] and b['H2']==original['n_H2'],gid
        status_counts[result['status']]+=1
        for stage,v in result['stages'].items():
            row={k:original[k] for k in ['sample_id','donor_id','tissue','gene_id','gene_name','n_total','library_size','library_scope','n_excluded_all_intronic']}
            row.update(stage=stage,n_H1=v['H1'] if v['resolved'] else '',n_H2=v['H2'] if v['resolved'] else '',
                       n_hap_unassigned=v['unassigned'],n_tagged_any_phase=v['assignable'],n_phase_sets=v['n_phase_sets'],phase_set=v['phase_set'],
                       p=v['p'],phasable_fraction=v['assignable']/len(reads) if reads and v['resolved'] else '',
                       n_supported_snps=v['supported'],loso_status=result['status'],
                       n_hp_masked=len(result['hp_mask']),n_loso_masked=len(result['loso_mask']),post_mask_max_delta=result['post_mask_max_delta'])
            versions.append(row)
        for pos,c in by_gene.get(gid,{}).items():
            markers.append(dict(gene_id=gid,pos_0based=pos,coverage=c['coverage'],deletions=c['deletions'],
                                deletion_fraction=c['deletions']/c['coverage'],homopolymer=c['homopolymer'],
                                hp_masked=pos in result['hp_mask'],loso_masked=pos in result['loso_mask']))
        trials.extend(dict(gene_id=gid,**v) for v in result['trials'])
        for name,obs in reads:
            tags=[]
            for mask in [set(),result['hp_mask'],result['hp_mask']|result['loso_mask']]:
                tags.append(call_haplotype([(h,q,ps) for pos,h,q,ps in obs if pos not in mask],min_log_odds,min_agreement)['haplotype'])
            tw.writerow([gid,name]+tags)
    tagfile.close();db.close()
    write_table(dest/'gene_counts.tsv',versions,list(versions[0]))
    write_table(dest/'markers.tsv',markers,['gene_id','pos_0based','coverage','deletions','deletion_fraction','homopolymer','hp_masked','loso_masked'])
    write_table(dest/'loso_trials.tsv',trials,['gene_id','pos_0based','p_before','p_after','delta','H1_after','H2_after','assignable_after','remaining_supported','eligible','reason'])
    params.update(status='complete',elapsed_seconds=time.time()-started,loso_status_counts=dict(status_counts),baseline_reproduced=True)
    (dest/'run.json').write_text(json.dumps(params,indent=2)+'\n')
