"""Read only requested phased genotypes from the exact public MAGE WGS release."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import pandas as pd
import pysam,json,re,argparse,os,time
p=argparse.ArgumentParser();p.add_argument("--remaining",action="store_true");p.add_argument("--initial",action="store_true");p.add_argument("--chromosome");args=p.parse_args()
S=Path(__file__).resolve().parents[1];O=S/'runs/mage_genetic_validation_2026-10-16';D=O/'genotypes';D.mkdir(exist_ok=True)
base='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/'
listing=(O/'sources/wgs_directory_listing.html').read_text()
files=re.findall(r'href="([^"]+\.vcf\.gz)"',listing)
urls={re.search(r'_(chr\d+)\.',f)[1]:base+f for f in files if re.search(r'_(chr\d+)\.',f)}
q=pd.read_csv(O/'wgs_query.tsv',sep='\t')
def run(chrom,z):
 out=D/(chrom+'.tsv.gz')
 if out.exists():return chrom,'cached'
 v=pysam.VariantFile(urls[chrom]);v.subset_samples(sorted(z.donor_id.unique()));rows=[]
 for site_number,((pos,ref,alt),g) in enumerate(z.groupby(['pos1','ref','alt'])):
  if site_number%10==0:print(chrom,'site',site_number,flush=True)
  for attempt in range(4):
   try:
    records=[x for x in v.fetch(chrom,int(pos)-1,int(pos)) if x.pos==pos and x.ref==ref and x.alts==(alt,)]
    break
   except (OSError,ValueError) as error:
    if attempt==3:raise
    print(chrom,pos,'retry',attempt+1,str(error),flush=True)
    try:v.close()
    except OSError:pass
    time.sleep(1)
    v=pysam.VariantFile(urls[chrom]);v.subset_samples(sorted(z.donor_id.unique()))
  for row in g.to_dict('records'):
   row.update(status='site_absent',GT='',alt_haplotype=0)
   if len(records)>1:row['status']='duplicate_records'
   elif records:
    rec=records[0];s=rec.samples[row['donor_id']];gt=s['GT']; row['GT']=('|' if s.phased else '/').join('.' if t is None else str(t) for t in gt)
    if not set(rec.filter).issubset({'PASS','.'}):row['status']='filter_failed'
    elif len(gt)!=2 or None in gt:row['status']='missing'
    elif gt[0]==gt[1]:row['status']='homozygous'
    elif not s.phased:row['status']='unphased'
    elif set(gt)=={0,1}:row.update(status='phased_heterozygous',alt_haplotype=gt.index(1)+1)
    else:row['status']='unsupported'
   rows.append(row)
 v.close();tmp=D/(chrom+'.'+str(os.getpid())+'.tmp.gz');pd.DataFrame(rows).to_csv(tmp,sep='\t',index=False);tmp.replace(out);return chrom,len(rows)
with ThreadPoolExecutor(max_workers=4) as ex:
 for f in as_completed([ex.submit(run,c,g) for c,g in q.groupby('chrom') if (not args.remaining or c not in ['chr1','chr10','chr11','chr12','chr13']) and (not args.initial or c in ['chr1','chr10','chr11','chr12','chr13']) and (not args.chromosome or c==args.chromosome)]):print(f.result(),flush=True)
if not all((D/(c+'.tsv.gz')).exists() for c in q.chrom.unique()):
 print('Remaining chromosome queries still running in primary process.',flush=True);raise SystemExit(0)
d=pd.concat([pd.read_csv(D/(c+'.tsv.gz'),sep='\t') for c in q.chrom.unique()]);assert len(d)==len(q)
d.to_csv(O/'genotypes.tsv.gz',sep='\t',index=False)
(O/'genotype_sources.json').write_text(json.dumps(urls,indent=2));print(d.status.value_counts().to_string())
