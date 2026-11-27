"""Prepare, run and strictly merge chromosome shards of a single sample."""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
from .wgs_haplotag import build_reference


def prepare(a):
    import pysam
    structures=build_reference(a.gtf)
    chromosomes=sorted({v[0]['geneChr'] for v in structures.values()})
    with pysam.AlignmentFile(str(a.bam),'rb') as bam:
        missing=set(chromosomes)-set(bam.references)
    if missing:raise ValueError('Annotation contigs absent from BAM: '+','.join(sorted(missing)))
    with pysam.VariantFile(str(a.vcf)) as vcf:
        if a.donor_id not in vcf.header.samples:raise ValueError('Donor absent from VCF')
        if not set(chromosomes)&set(vcf.header.contigs):raise ValueError('No shared VCF/annotation contigs')
    if a.donor_id=='GTEX-WY7C':raise ValueError('Contaminated donor excluded')
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    (out/'logs').mkdir();(out/'shards').mkdir()
    config={k:str(getattr(a,k).resolve()) for k in ['bam','vcf','fasta','gtf','scotch_root']}
    config.update({k:getattr(a,k) for k in ['sample_id','donor_id','tissue','phase_scope']})
    manifest=dict(config=config,chromosomes=chromosomes,expected_genes=sorted(structures),
                  output=str(out),status='prepared')
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(len(chromosomes))


def worker(a):
    m=json.loads(a.manifest.read_text());cfg=m['config'];chrom=m['chromosomes'][a.index]
    out=Path(m['output'])/'shards'/f'{a.index:03d}'
    cmd=[sys.executable,'-u','-m','hapbench.wgs_haplotag']
    for k,v in cfg.items():cmd += ['--'+k.replace('_','-'),str(v)]
    cmd += ['--out',str(out),'--chromosomes',chrom,'--marker-qc']
    subprocess.run(cmd,check=True)


def read_rows(path):
    with open(path) as f:return list(csv.DictReader(f,delimiter='\t'))


def concat_tables(paths,dest,library=None):
    opener=gzip.open if str(dest).endswith('.gz') else open
    fields=None
    with opener(dest,'wt') as output:
        for path in paths:
            with opener(path,'rt') as f:
                reader=csv.DictReader(f,delimiter='\t')
                if fields is None:
                    fields=reader.fieldnames;writer=csv.DictWriter(output,fieldnames=fields,delimiter='\t');writer.writeheader()
                elif reader.fieldnames!=fields:raise ValueError('Schema mismatch: '+str(path))
                for row in reader:
                    if library is not None:
                        row['library_size']=library;row['library_scope']='all_assigned_genes'
                    writer.writerow(row)


def merge(a):
    m=json.loads(a.manifest.read_text());root=Path(m['output']);shards=[root/'shards'/f'{i:03d}' for i in range(len(m['chromosomes']))]
    metas=[];qcmetas=[];genes=set();library=0;expected=set(m['expected_genes']);qc=Counter()
    for i,s in enumerate(shards):
        meta=json.loads((s/'run.json').read_text());qmeta=json.loads((s/'marker_qc/run.json').read_text())
        if meta['status']!='complete' or qmeta['status']!='complete' or not qmeta['baseline_reproduced']:
            raise ValueError('Incomplete shard: '+str(s))
        args=meta['arguments']
        if args.get('chromosomes')!=[m['chromosomes'][i]] or args.get('genes') or not args.get('marker_qc'):
            raise ValueError('Wrong shard scope')
        for k,v in m['config'].items():
            if args[k]!=v:raise ValueError('Input mismatch: '+k)
        if metas:
            for k in ['scotch_preprocessing_sha256','gtf_sha256','code_sha256','scotch_commit','pysam']:
                if meta[k]!=metas[0][k]:raise ValueError('Shard provenance mismatch: '+k)
            if {k:v for k,v in args.items() if k not in ['out','chromosomes']}!={k:v for k,v in metas[0]['arguments'].items() if k not in ['out','chromosomes']}:
                raise ValueError('Shard parameters differ')
            ignore={'elapsed_seconds','loso_status_counts'}
            if {k:v for k,v in qmeta.items() if k not in ignore}!={k:v for k,v in qcmetas[0].items() if k not in ignore}:
                raise ValueError('Marker QC parameters differ')
        rows=read_rows(s/'gene_counts.tsv');ids=[r['gene_id'] for r in rows]
        if len(set(ids))!=len(ids) or genes&set(ids):raise ValueError('Duplicate gene across shards')
        genes.update(ids);local=sum(int(r['n_total']) for r in rows)
        if local!=meta['library_size']:raise ValueError('Shard total mismatch')
        for r in rows:
            if int(r['library_size'])!=local or r['library_scope']!='chromosome_shard':raise ValueError('Invalid shard denominator')
        stage_rows=read_rows(s/'marker_qc/gene_counts.tsv')
        baseline={r['gene_id']:r for r in rows};stagekeys=set()
        for r in stage_rows:
            key=(r['gene_id'],r['stage'])
            if key in stagekeys:raise ValueError('Duplicate stage key')
            stagekeys.add(key)
            if int(r['n_total'])!=int(baseline[r['gene_id']]['n_total']) or int(r['library_size'])!=local:
                raise ValueError('Marker masking changed total/library')
        if stagekeys!={(g,v) for g in ids for v in ['baseline','marker_qc','loso_015']}:
            raise ValueError('Missing stage rows')
        library+=local;qc.update(meta['qc']);metas.append(meta);qcmetas.append(qmeta)
    if genes!=expected:raise ValueError('Incomplete or unexpected gene coverage')
    if not qc['usable_markers']:raise ValueError('No usable markers across all shards')
    dest=root/'merged';dest.mkdir(exist_ok=False);(dest/'marker_qc').mkdir()
    # Catch malformed multi-primary QNAMEs across chromosomes; do not double count silently.
    db=sqlite3.connect(dest/'qname_validation.sqlite');db.execute('CREATE TABLE names (name TEXT PRIMARY KEY)')
    for s in shards:
        with sqlite3.connect(s/'seen_reads.sqlite') as source:
            try:db.executemany('INSERT INTO names VALUES (?)',source.execute('SELECT name FROM seen'))
            except sqlite3.IntegrityError:raise ValueError('Primary QNAME repeated across chromosome shards; merge refused')
        db.commit()
    db.close()
    for name in ['gene_counts.tsv','phase_set_counts.tsv','read_assignments.tsv.gz']:
        concat_tables([s/name for s in shards],dest/name,library if name=='gene_counts.tsv' else None)
    for name in ['gene_counts.tsv','markers.tsv','loso_trials.tsv','read_haplotags.tsv.gz']:
        concat_tables([s/'marker_qc'/name for s in shards],dest/'marker_qc'/name,library if name=='gene_counts.tsv' else None)
    merged=dict(status='complete',manifest=str(a.manifest.resolve()),library_size=library,n_genes=len(genes),
                qc=dict(qc),shards=[str(s) for s in shards],shard_runs=metas,marker_qc_runs=qcmetas,
                qname_cross_shard_check='passed',library_scope='all_assigned_genes')
    (dest/'run.json').write_text(json.dumps(merged,indent=2)+'\n')
    (dest/'marker_qc/run.json').write_text(json.dumps(dict(status='complete',baseline_reproduced=True,
        shard_runs=qcmetas,library_size=library),indent=2)+'\n')
    print('Merged',len(shards),'shards;',library,'assigned reads;',len(genes),'genes')


def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    prep=sub.add_parser('prepare')
    for k in ['bam','vcf','fasta','gtf','scotch-root','out']:prep.add_argument('--'+k,type=Path,required=True)
    for k in ['sample-id','donor-id','tissue']:prep.add_argument('--'+k,required=True)
    prep.add_argument('--phase-scope',choices=['PS','chromosome'],default='PS')
    w=sub.add_parser('worker');w.add_argument('--manifest',type=Path,required=True);w.add_argument('--index',type=int,required=True)
    mg=sub.add_parser('merge');mg.add_argument('--manifest',type=Path,required=True)
    a=p.parse_args();{'prepare':prepare,'worker':worker,'merge':merge}[a.command](a)


if __name__=='__main__':main()
