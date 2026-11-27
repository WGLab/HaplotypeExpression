"""SCOTCH reference-guided gene assignment plus direct phased-WGS SNV haplotagging.
No RNA phasing, EM allocation, novel transcript discovery or expression prior.
"""
import argparse
import bisect
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import re
import sqlite3
import subprocess
import time


def open_text(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def fingerprint(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()


def build_reference(gtf):
    """GTF exon partition equivalent to SCOTCH's global BEDOPS partition.

    Retain transcript -> atomic-exon membership; never substitute exon union
    with empty isoformInfo as LA-light did. Coordinates are 0-based half-open.
    """
    genes={};tx=defaultdict(lambda:defaultdict(list));bounds=defaultdict(set)
    with open_text(gtf) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):continue
            c=line.rstrip().split('\t')
            if c[2] not in ('gene','exon'):continue
            a=dict(re.findall(r'(\w+) "([^"]*)"',c[8]))
            gid=a.get('gene_id')
            if not gid:raise ValueError('GTF feature without gene_id')
            start,end=int(c[3])-1,int(c[4])
            if end<=start:raise ValueError('Invalid GTF interval')
            if gid not in genes:
                genes[gid]=dict(geneID=gid,geneName=a.get('gene_name',gid),geneChr=c[0],geneStrand=c[6],geneStart=start,geneEnd=end)
            info=genes[gid]
            if (info['geneChr'],info['geneStrand'])!=(c[0],c[6]):raise ValueError('Gene ID reused across loci: '+gid)
            info['geneStart']=min(start,info['geneStart']);info['geneEnd']=max(end,info['geneEnd'])
            if c[2]=='exon':
                tid=a.get('transcript_id')
                if not tid:raise ValueError('Exon without transcript_id')
                tx[gid][tid].append((start,end));bounds[c[0]].update([start,end])
    bounds={c:sorted(v) for c,v in bounds.items()};result={}
    for gid,transcripts in tx.items():
        info=genes[gid];b=bounds[info['geneChr']];membership={};all_segments=set()
        for tid,intervals in transcripts.items():
            segments=set()
            for start,end in intervals:
                i,j=bisect.bisect_left(b,start),bisect.bisect_left(b,end)
                segments.update(zip(b[i:j],b[i+1:j+1]))
            membership[tid]=segments;all_segments.update(segments)
        exons=sorted(all_segments);lookup={v:i for i,v in enumerate(exons)}
        isoforms={tid:sorted(lookup[v] for v in segments) for tid,segments in membership.items()}
        info.update(numofExons=len(exons),numofIsoforms=len(isoforms),isoformNames=list(isoforms))
        result[gid]=[info,exons,isoforms]
    if not result:raise ValueError('No annotated exon/transcript structures')
    return result


class GeneIndex:
    def __init__(self,structures,bin_size=100000):
        self.structures=structures;self.bin_size=bin_size;self.bins=defaultdict(list)
        for gid,(info,_,_) in structures.items():
            for b in range(info['geneStart']//bin_size,(info['geneEnd']-1)//bin_size+1):self.bins[info['geneChr'],b].append(gid)

    def candidates(self,chrom,start,end):
        gids=set()
        for b in range(start//self.bin_size,(end-1)//self.bin_size+1):gids.update(self.bins.get((chrom,b),[]))
        return [self.structures[g] for g in sorted(gids) if self.structures[g][0]['geneStart']<end and self.structures[g][0]['geneEnd']>start]


def load_scotch(root):
    source=Path(root)/'src/preprocessing.py'
    spec=importlib.util.spec_from_file_location('hapbench_scotch_preprocessing',source)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    for name in ['choose_gene_from_meta','map_read_to_gene','detect_poly_parse','poly_tail','sort_multigeneInfo']:
        if not hasattr(module,name):raise ValueError('SCOTCH missing '+name)
    return module


def assign_gene(read,index,scotch,fasta,args):
    infos=index.candidates(read.reference_name,read.reference_start,read.reference_end)
    if not infos:return None,'no_gene',0,''
    infos=scotch.sort_multigeneInfo(infos)
    poly,_=scotch.detect_poly_parse(read,window=15,n=10)
    if len(infos)==1:
        ind=0
        resolved_poly=poly and scotch.poly_tail(read,infos[0][0],fasta,window=15,threshold=8)
        novel,known,scores=scotch.map_read_to_gene(read,infos[0],args.match_low,args.match_high,0,80,.4,pacbio=False,poly=resolved_poly,fasta_handle=fasta)
    else:
        ind,novel,known,scores=scotch.choose_gene_from_meta(read,infos,args.match_low,args.match_high,0,80,.4,pacbio=False,poly=poly,fasta_handle=fasta,bulk=True)
    if ind<0:return None,'no_gene',len(infos),''
    category='novel_pattern' if novel is not None else 'known_compatible' if known is not None and sum(known[1])>0 else 'uncategorized'
    score=max(scores) if scores else None
    return infos[ind],category,len(infos),score


def call_haplotype(observations,min_log_odds=math.log(99),min_weighted_agreement=.8):
    """Each observation = (H1/H2 allele support, capped Phred Q, phase set).
    Symmetric substitution likelihood, equal priors; not empirical confidence.
    """
    n1=sum(h==1 for h,q,ps in observations);n2=sum(h==2 for h,q,ps in observations)
    majority='H1' if n1>n2 else 'H2' if n2>n1 else 'unassigned'
    phases=sorted(set(ps for h,q,ps in observations))
    weights=[(h,math.log((1-10**(-q/10))/(10**(-q/10)/3))) for h,q,ps in observations]
    w1=sum(w for h,w in weights if h==1);w2=sum(w for h,w in weights if h==2)
    llr=w1-w2;agreement=max(w1,w2)/(w1+w2) if w1+w2 else 0
    if not observations:status='no_informative_snv'
    elif len(phases)>1:status='multiple_phase_sets'
    elif abs(llr)<min_log_odds:status='low_likelihood_margin'
    elif agreement<min_weighted_agreement:status='conflicting_markers'
    else:status='assigned'
    tag=('H1' if llr>0 else 'H2') if status=='assigned' else 'unassigned'
    return dict(haplotype=tag,hap_status=status,majority=majority,phase_set=phases[0] if len(phases)==1 else '',n_H1_sites=n1,n_H2_sites=n2,log_likelihood_ratio=llr,weighted_agreement=agreement,model_posterior=1/(1+math.exp(-min(abs(llr),700))) if observations and len(phases)==1 else '',has_conflict=bool(n1 and n2))


def load_markers(vcf,chrom,donor,fasta,phase_scope,qc):
    markers={};invalid=set()
    for r in vcf.fetch(chrom):
        if set(r.filter.keys())-{'PASS','.'}:qc['vcf_filtered']+=1;continue
        gt=r.samples[donor];alleles=gt.get('GT')
        if not alleles or len(alleles)!=2 or None in alleles or alleles[0]==alleles[1] or not gt.phased:continue
        if any(i>=len(r.alleles) for i in alleles):raise ValueError('Invalid GT allele index')
        a,b=(r.alleles[i].upper() for i in alleles)
        if len(r.ref)!=1 or a not in 'ACGT' or b not in 'ACGT' or len(a)!=1 or len(b)!=1:qc['non_snv_het']+=1;continue
        pos=r.start
        if fasta.fetch(chrom,pos,pos+1).upper()!=r.ref.upper():raise ValueError(f'VCF/FASTA REF mismatch: {chrom}:{pos+1}')
        ps=gt.get('PS')
        if phase_scope=='chromosome':ps='chromosome:'+chrom
        elif ps is None:qc['phased_het_without_PS']+=1;continue
        else:ps=chrom+':'+str(ps)
        if pos in markers or pos in invalid:invalid.add(pos);markers.pop(pos,None);continue
        markers[pos]=(a,b,ps)
    qc['duplicate_variant_positions']+=len(invalid)
    qc['usable_markers']+=len(markers)
    return sorted(markers),markers


def aligned_marker_bases(read,positions,markers,include_deletions=False):
    """Walk CIGAR without expanding intron skips; BAM SEQ is alignment-oriented."""
    ref=read.reference_start;query=0
    for op,length in read.cigartuples or []:
        if op in (0,7,8):
            i=bisect.bisect_left(positions,ref)
            while i<len(positions) and positions[i]<ref+length:
                pos=positions[i];qpos=query+pos-ref
                yield pos,qpos,markers[pos]
                i+=1
            ref+=length;query+=length
        elif op in (1,4):query+=length
        elif op in (2,3):
            if op==2 and include_deletions:
                i=bisect.bisect_left(positions,ref)
                while i<len(positions) and positions[i]<ref+length:
                    yield positions[i],None,markers[positions[i]]
                    i+=1
            ref+=length
        elif op in (5,6):pass
        else:raise ValueError('Unsupported CIGAR operation')


def in_exons(pos,exons):
    i=bisect.bisect_right(exons,(pos,float('inf')))-1
    return i>=0 and exons[i][0]<=pos<exons[i][1]


def has_exonic_alignment(read, exons):
    """Require an aligned query base in the assigned gene's exon union (not D/N)."""
    for start, end in read.get_blocks():
        i = bisect.bisect_right(exons, (start, float('inf'))) - 1
        if i >= 0 and exons[i][1] > start:
            return True
        i += 1
        if i < len(exons) and exons[i][0] < end:
            return True
    return False


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['bam','vcf','fasta','gtf','scotch-root','out']:p.add_argument('--'+name,type=Path,required=True)
    for name in ['sample-id','donor-id','tissue']:p.add_argument('--'+name,required=True)
    p.add_argument('--genes',nargs='+',help='Pilot target IDs/names; retain ALL competing genes for assignment')
    p.add_argument('--chromosomes',nargs='+',help='Chromosome shard; library size is shard-local until merge')
    p.add_argument('--phase-scope',choices=['PS','chromosome'],default='PS',help='chromosome explicitly asserts consistent chromosome-wide GT orientation')
    p.add_argument('--marker-scope',choices=['exonic','gene_body'],default='exonic')
    p.add_argument('--min-mapq',type=int,default=20)
    p.add_argument('--min-baseq',type=int,default=10)
    p.add_argument('--max-baseq',type=int,default=30)
    p.add_argument('--min-log-odds',type=float,default=math.log(99))
    p.add_argument('--min-weighted-agreement',type=float,default=.8)
    p.add_argument('--match-low',type=float,default=.1)
    p.add_argument('--match-high',type=float,default=.6)
    p.add_argument('--site-audit',action='store_true',help='Write per-read marker observations; use for pilot')
    p.add_argument('--marker-qc',action='store_true',help='Export observations and run homopolymer/DEL then LOSO 0.15 QC')
    args=p.parse_args()
    if not 0<args.min_baseq<=args.max_baseq or not .5<=args.min_weighted_agreement<=1 or args.min_log_odds<=0:raise ValueError('Invalid haplotag thresholds')
    if 'GTEX-WY7C' in args.sample_id or 'GTEX-WY7C' in args.donor_id:raise ValueError('WY7C excluded: user-confirmed contaminated sample')
    import pysam
    args.out.mkdir(parents=True,exist_ok=False);started=time.time()
    scotch=load_scotch(args.scotch_root);structures=build_reference(args.gtf);index=GeneIndex(structures)
    if args.chromosomes:
        unknown=set(args.chromosomes)-{v[0]['geneChr'] for v in structures.values()}
        if unknown:raise ValueError('Unknown annotation chromosomes: '+','.join(sorted(unknown)))
        structures={g:v for g,v in structures.items() if v[0]['geneChr'] in args.chromosomes}
        index=GeneIndex(structures)
    qc=Counter();counts=defaultdict(Counter);phase_counts=defaultdict(Counter)
    fasta=pysam.FastaFile(str(args.fasta));vcf=pysam.VariantFile(str(args.vcf))
    if args.donor_id not in vcf.header.samples:raise ValueError('Donor not in VCF')
    vcf.subset_samples([args.donor_id]);bam=pysam.AlignmentFile(str(args.bam),'rb')
    target=set()
    if args.genes:
        for query in args.genes:
            matches=[g for g,v in structures.items() if query in (g,v[0]['geneName'])]
            if not matches:raise ValueError('Unknown target gene: '+query)
            target.update(matches)
    intervals=defaultdict(list)
    for gid,(info,_,_) in structures.items():
        if not target or gid in target:intervals[info['geneChr']].append((info['geneStart'],info['geneEnd']))
    missing=set(intervals)-set(bam.references)
    if missing:raise ValueError('Annotation contigs absent from BAM: '+','.join(sorted(missing)))
    missing=set(intervals)-set(vcf.header.contigs)
    qc['annotation_contigs_without_vcf']=len(missing)
    if not set(intervals)&set(vcf.header.contigs) and not args.chromosomes:raise ValueError('No shared VCF/annotation contigs; check naming')
    seen=sqlite3.connect(args.out/'seen_reads.sqlite');seen.execute('CREATE TABLE seen (name TEXT PRIMARY KEY)');seen.execute('PRAGMA synchronous=OFF')
    if args.marker_qc:
        from .marker_qc import homopolymer_at, run_qc
        seen.execute('CREATE TABLE evidence (gene TEXT, qname TEXT, observations TEXT)')
        seen.execute('CREATE INDEX evidence_gene ON evidence(gene)')
    marker_stats=defaultdict(Counter);hp_cache={}
    read_fields=['sample_id','donor_id','tissue','qname','gene_id','gene_name','gene_assignment','n_candidate_genes','mapping_score','haplotype','hap_status','majority','phase_set','n_H1_sites','n_H2_sites','log_likelihood_ratio','weighted_agreement','model_posterior','has_conflict','n_other_bases','n_low_quality_sites']
    read_file=gzip.open(args.out/'read_assignments.tsv.gz','wt');writer=csv.DictWriter(read_file,fieldnames=read_fields,delimiter='\t');writer.writeheader()
    site_file=gzip.open(args.out/'site_observations.tsv.gz','wt') if args.site_audit else None
    if site_file:
        sw=csv.writer(site_file,delimiter='\t');sw.writerow(['qname','gene_id','chrom','pos_1based','base','baseq','H1_allele','H2_allele','phase_set','status'])
    for chrom in sorted(intervals):
        positions,markers=load_markers(vcf,chrom,args.donor_id,fasta,args.phase_scope,qc) if chrom in vcf.header.contigs else ([],{})
        if target:
            ranges=[]
            for start,end in sorted(intervals[chrom]):
                if ranges and start<=ranges[-1][1]:ranges[-1]=(ranges[-1][0],max(end,ranges[-1][1]))
                else:ranges.append((start,end))
        else:ranges=[(0,bam.get_reference_length(chrom))]
        for start,end in ranges:
            for read in bam.fetch(chrom,start,end):
                qc['alignments_seen']+=1
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:qc['excluded_alignment_flag']+=1;continue
                if read.mapping_quality==255 or read.mapping_quality<args.min_mapq:qc['low_or_unknown_mapq']+=1;continue
                if read.query_sequence is None:qc['missing_sequence']+=1;continue
                before=seen.total_changes;seen.execute('INSERT OR IGNORE INTO seen VALUES (?)',(read.query_name,))
                if seen.total_changes==before:qc['repeated_primary_qname']+=1;continue
                if seen.total_changes%10000==0:seen.commit()
                info,category,nc,score=assign_gene(read,index,scotch,fasta,args)
                if info is None:qc['no_gene']+=1;continue
                gid=info[0]['geneID']
                if target and gid not in target:qc['assigned_to_competing_gene_outside_targets']+=1;continue
                if not has_exonic_alignment(read, info[1]):
                    qc['excluded_all_intronic_after_gene_assignment']+=1
                    counts[gid]['n_excluded_all_intronic']+=1
                    continue
                obs=[];stored=[];other=low=0
                for pos,qpos,(a,b,ps) in aligned_marker_bases(read,positions,markers,include_deletions=args.marker_qc):
                    if not info[0]['geneStart']<=pos<info[0]['geneEnd']:continue
                    if args.marker_scope=='exonic' and not in_exons(pos,info[1]):continue
                    if args.marker_qc:
                        key=(gid,chrom,pos)
                        marker_stats[key]['coverage']+=1
                        if pos not in hp_cache:
                            left=fasta.fetch(chrom,max(0,pos-20),pos).upper()
                            right=fasta.fetch(chrom,pos+1,pos+21).upper()
                            hp_cache[pos]=max(homopolymer_at(left,a,right),homopolymer_at(left,b,right))
                        marker_stats[key]['homopolymer']=hp_cache[pos]
                        if qpos is None:
                            marker_stats[key]['deletions']+=1
                            if site_file:sw.writerow([read.query_name,gid,chrom,pos+1,'DEL','',a,b,ps,'deletion'])
                            continue
                    base=read.query_sequence[qpos].upper();q=read.query_qualities[qpos] if read.query_qualities is not None else None
                    if q is None or q==255 or q<args.min_baseq:status='low_or_missing_baseq';low+=1
                    elif base not in (a,b):status='other_base';other+=1
                    else:
                        h=1 if base==a else 2;status='H'+str(h);obs.append((h,min(q,args.max_baseq),ps));stored.append((pos,h,min(q,args.max_baseq),ps))
                    if site_file:sw.writerow([read.query_name,gid,chrom,pos+1,base,q,a,b,ps,status])
                call=call_haplotype(obs,args.min_log_odds,args.min_weighted_agreement)
                if args.marker_qc:
                    seen.execute('INSERT INTO evidence VALUES (?,?,?)',(gid,read.query_name,json.dumps(stored)))
                writer.writerow(dict(sample_id=args.sample_id,donor_id=args.donor_id,tissue=args.tissue,qname=read.query_name,gene_id=gid,gene_name=info[0]['geneName'],gene_assignment=category,n_candidate_genes=nc,mapping_score=score,n_other_bases=other,n_low_quality_sites=low,**call))
                c=counts[gid];c['n_total']+=1;c['n_'+call['haplotype']]+=1;c['status_'+call['hap_status']]+=1
                c['n_conflicting_reads']+=int(call['has_conflict']);c['n_multiple_gene_candidates']+=int(nc>1)
                c['n_'+category]+=1;c['majority_'+call['majority']]+=1
                if call['haplotype']!='unassigned':phase_counts[gid,call['phase_set']][call['haplotype']]+=1
                qc['assigned_gene_reads']+=1
        seen.commit();hp_cache.clear();print(chrom,dict(qc),flush=True)
    read_file.close()
    if site_file:site_file.close()
    seen.close();bam.close();vcf.close();fasta.close()
    rows=[];blocks=[];library=sum(c['n_total'] for c in counts.values())
    gene_phases=defaultdict(list)
    for gid,ps in phase_counts:gene_phases[gid].append(ps)
    for gid,(info,_,_) in structures.items():
        if target and gid not in target:continue
        c=counts[gid];sets=gene_phases[gid]
        resolved=len(sets)<=1
        h1=c['n_H1'] if resolved else '';h2=c['n_H2'] if resolved else ''
        row=dict(sample_id=args.sample_id,donor_id=args.donor_id,tissue=args.tissue,gene_id=gid,gene_name=info['geneName'],n_total=c['n_total'],n_H1=h1,n_H2=h2,n_hap_unassigned=c['n_unassigned'],n_tagged_any_phase=c['n_H1']+c['n_H2'],n_phase_sets=len(sets),phase_set=sets[0] if len(sets)==1 else '',gene_haplotype_status='single_phase_or_no_tags' if resolved else 'multiple_phase_sets_not_aggregated',phasable_fraction=(h1+h2)/c['n_total'] if resolved and c['n_total'] else '',library_size=library,library_scope='target_subset' if target else 'all_assigned_genes')
        row.update({k:c[k] for k in ['n_excluded_all_intronic','n_conflicting_reads','n_multiple_gene_candidates','n_known_compatible','n_novel_pattern','n_uncategorized','majority_H1','majority_H2','majority_unassigned']})
        rows.append(row)
        for ps in sets:blocks.append(dict(gene_id=gid,phase_set=ps,n_H1=phase_counts[gid,ps]['H1'],n_H2=phase_counts[gid,ps]['H2']))
    with open(args.out/'gene_counts.tsv','w') as f:
        if args.chromosomes:
            for row in rows:row['library_scope']='chromosome_shard'
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    with open(args.out/'phase_set_counts.tsv','w') as f:
        w=csv.DictWriter(f,fieldnames=['gene_id','phase_set','n_H1','n_H2'],delimiter='\t');w.writeheader();w.writerows(blocks)
    try:commit=subprocess.check_output(['git','-C',str(args.scotch_root),'rev-parse','HEAD'],text=True).strip()
    except subprocess.CalledProcessError:commit='unknown'
    status='complete' if qc['usable_markers'] or args.chromosomes else 'no_usable_markers'
    meta=dict(status=status,arguments={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},qc=dict(qc),elapsed_seconds=time.time()-started,scotch_commit=commit,scotch_preprocessing_sha256=fingerprint(args.scotch_root/'src/preprocessing.py'),gtf_sha256=fingerprint(args.gtf),code_sha256=fingerprint(__file__),pysam=pysam.__version__,gene_assignment='SCOTCH initial reference-guided gene choice; no discovery or summary reranking',likelihood='equal prior; symmetric substitutions; capped baseQ; posterior is model-based not calibrated',duplicate_policy='retain duplicate flag, exclude secondary/supplementary/QCfail; first primary per QNAME',library_size=library)
    (args.out/'run.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta,indent=2))
    if status!='complete':raise SystemExit('No usable phased SNVs: inspect phase scope / VCF / contigs')
    if args.marker_qc:
        run_qc(args.out, rows, marker_stats, args.min_log_odds, args.min_weighted_agreement)


if __name__=='__main__':main()
