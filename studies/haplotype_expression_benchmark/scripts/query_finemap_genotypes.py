#!/usr/bin/env python3
"""Query exact b38 fine-mapped SNVs in indexed, phased WGS; requires pysam."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path
import pysam

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--queries',required=True)
    p.add_argument('--vcf',required=True)
    p.add_argument('--out',required=True)
    a=p.parse_args()
    v=pysam.VariantFile(a.vcf)
    with open(a.queries) as f: rows=list(csv.DictReader(f,delimiter='\t'))
    if not rows: raise ValueError('Empty query list')
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    counts=Counter()
    fields=list(rows[0])+['status','GT','alt_haplotype','PS','record_filter','GQ','DP']
    with open(a.out,'w') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader()
        for q in rows:
            r=dict(q,status='site_absent',GT='',alt_haplotype='',PS='',record_filter='',GQ='',DP='')
            chrom=q['chrom'];pos=int(q['pos1'])
            if q['donor_id'] not in v.header.samples:
                r['status']='donor_absent'
            elif chrom not in v.header.contigs:
                r['status']='contig_absent'
            else:
                at=[x for x in v.fetch(chrom,pos-1,pos) if x.pos==pos]
                exact=[x for x in at if x.ref==q['ref'] and x.alts==(q['alt'],)]
                if len(exact)>1: r['status']='duplicate_records'
                elif not exact and at: r['status']='alleles_mismatch_or_multiallelic'
                elif exact:
                    s=exact[0].samples[q['donor_id']];gt=s.get('GT')
                    r['record_filter']=';'.join(exact[0].filter.keys())
                    r['GQ']=s.get('GQ','');r['DP']=s.get('DP','')
                    r['GT']=('|' if s.phased else '/').join('.' if x is None else str(x) for x in (gt or ()))
                    r['PS']=s.get('PS','')
                    if not gt or len(gt)!=2 or None in gt: r['status']='missing_or_nondiploid'
                    elif gt[0]==gt[1]: r['status']='homozygous'
                    elif not s.phased: r['status']='unphased_heterozygous'
                    elif set(gt)=={0,1}:
                        r['status']='phased_heterozygous';r['alt_haplotype']=gt.index(1)+1
                    else: r['status']='unsupported_genotype'
            w.writerow(r);counts[r['status']]+=1
    v.close()
    Path(a.out+'.summary.json').write_text(json.dumps({'args':vars(a),'n_queries':len(rows),'status_counts':dict(counts),'coordinate_base':1,'alt_haplotype':'VCF order only; confirm consistency with RNA orientation separately'},indent=2)+'\n')

if __name__=='__main__': main()
