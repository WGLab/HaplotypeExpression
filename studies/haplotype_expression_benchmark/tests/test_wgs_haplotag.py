import argparse
from collections import Counter
import csv
import gzip
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from hapbench.wgs_haplotag import call_haplotype, build_reference, GeneIndex, aligned_marker_bases, load_markers, in_exons, has_exonic_alignment
try:
    import pysam
except ImportError:
    pysam=None


class LikelihoodTests(unittest.TestCase):
    def test_swap_symmetry(self):
        a=call_haplotype([(1,20,'p'),(1,30,'p')])
        b=call_haplotype([(2,20,'p'),(2,30,'p')])
        self.assertEqual(a['haplotype'],'H1');self.assertEqual(b['haplotype'],'H2')
        self.assertAlmostEqual(a['log_likelihood_ratio'],-b['log_likelihood_ratio'])

    def test_quality_weighting_is_not_simple_majority(self):
        a=call_haplotype([(1,30,'p'),(2,10,'p'),(2,10,'p')],min_log_odds=1,min_weighted_agreement=.5)
        self.assertEqual(a['majority'],'H2');self.assertEqual(a['haplotype'],'H1')
        self.assertEqual(call_haplotype([(1,30,'p'),(2,10,'p'),(2,10,'p')])['haplotype'],'unassigned')

    def test_no_evidence_and_tie(self):
        self.assertEqual(call_haplotype([])['hap_status'],'no_informative_snv')
        self.assertEqual(call_haplotype([(1,20,'p'),(2,20,'p')])['haplotype'],'unassigned')

    def test_multiple_phase_sets(self):
        self.assertEqual(call_haplotype([(1,30,'p'),(1,30,'q')])['hap_status'],'multiple_phase_sets')

    def test_low_quality_single_site(self):
        self.assertEqual(call_haplotype([(1,10,'p')])['haplotype'],'unassigned')
        self.assertEqual(call_haplotype([(1,20,'p')])['haplotype'],'H1')


@unittest.skipIf(pysam is None,'pysam required')
class BamTests(unittest.TestCase):
    def test_exonic_filter_uses_assigned_gene_and_aligned_bases(self):
        r=pysam.AlignedSegment();r.reference_start=40;r.cigartuples=[(0,20)]
        self.assertFalse(has_exonic_alignment(r,[(0,20),(100,120)]))
        self.assertTrue(has_exonic_alignment(r,[(40,80)]))
        r.reference_start=0;r.cigartuples=[(0,20),(3,80),(0,20)]
        self.assertFalse(has_exonic_alignment(r,[(40,80)]))
        self.assertTrue(has_exonic_alignment(r,[(0,20),(100,120)]))
        r.cigartuples=[(0,20),(2,80),(0,20)]
        self.assertFalse(has_exonic_alignment(r,[(40,80)]))
        r.reference_start=19;r.cigartuples=[(0,30)]
        self.assertTrue(has_exonic_alignment(r,[(0,20)]))

    def test_vcf_phase_and_duplicate_position_filters(self):
        with tempfile.TemporaryDirectory() as d:
            d=Path(d);fa=d/'ref.fa';fa.write_text('>chr1\n'+'A'*100+'\n');pysam.faidx(str(fa))
            v=d/'v.vcf'
            v.write_text('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n##FILTER=<ID=LowQual,Description="low">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n##FORMAT=<ID=PS,Number=1,Type=Integer,Description="PS">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tD\n'+
                'chr1\t11\t.\tA\tG\t60\tPASS\t.\tGT:PS\t0|1:1\n'+
                'chr1\t21\t.\tA\tG\t60\tPASS\t.\tGT:PS\t0/1:1\n'+
                'chr1\t31\t.\tA\tG\t60\tPASS\t.\tGT:PS\t0|1:.\n'+
                'chr1\t41\t.\tA\tG\t60\tPASS\t.\tGT:PS\t0|1:1\n'+
                'chr1\t41\t.\tA\tC\t60\tPASS\t.\tGT:PS\t0|1:1\n'+
                'chr1\t51\t.\tA\tG\t60\tLowQual\t.\tGT:PS\t0|1:1\n'+
                'chr1\t61\t.\tA\tC,G\t60\tPASS\t.\tGT:PS\t1|2:1\n')
            pysam.tabix_compress(str(v),str(v)+'.gz',force=True);pysam.tabix_index(str(v)+'.gz',preset='vcf',force=True)
            with pysam.VariantFile(str(v)+'.gz') as vf,pysam.FastaFile(str(fa)) as ff:
                qc=Counter();positions,markers=load_markers(vf,'chr1','D',ff,'PS',qc)
                self.assertEqual(positions,[10,60]);self.assertEqual(markers[60][:2],('C','G'))
                self.assertEqual(qc['duplicate_variant_positions'],1)
                positions,markers=load_markers(vf,'chr1','D',ff,'chromosome',Counter())
                self.assertEqual(positions,[10,30,60])

    def test_cigar_skips_introns_deletions_and_softclips(self):
        r=pysam.AlignedSegment();r.reference_start=100;r.cigartuples=[(4,2),(0,5),(3,100),(0,5),(2,2),(0,3)];r.query_sequence='A'*15
        positions=[100,104,105,204,205,209,210,211,212,214]
        markers={p:('A','G','p') for p in positions}
        found=[(p,q) for p,q,_ in aligned_marker_bases(r,positions,markers)]
        self.assertEqual(found,[(100,2),(104,6),(205,7),(209,11),(212,12),(214,14)])
        with_deletions=[(p,q) for p,q,_ in aligned_marker_bases(r,positions,markers,include_deletions=True)]
        self.assertEqual(with_deletions,[(100,2),(104,6),(205,7),(209,11),(210,None),(211,None),(212,12),(214,14)])

    def test_reference_and_native_scotch_pipeline(self):
        root=os.environ.get('SCOTCH_ROOT')
        if not root:self.skipTest('Set SCOTCH_ROOT for real SCOTCH integration')
        with tempfile.TemporaryDirectory() as d:
            d=Path(d);gtf=d/'genes.gtf'
            rows=[]
            for gid,name,start,end,exons in [('g1','OUTER',1,120,[(1,20),(101,120)]),('g2','INNER',41,80,[(41,80)])]:
                rows.append(f'chr1\tx\tgene\t{start}\t{end}\t.\t+\t.\tgene_id "{gid}"; gene_name "{name}";')
                for s,e in exons:rows.append(f'chr1\tx\texon\t{s}\t{e}\t.\t+\t.\tgene_id "{gid}"; gene_name "{name}"; transcript_id "{gid}t";')
            gtf.write_text('\n'.join(rows)+'\n');structures=build_reference(gtf)
            self.assertEqual(structures['g1'][1],[(0,20),(100,120)])
            self.assertEqual(structures['g1'][2],{'g1t':[0,1]})
            self.assertEqual(len(GeneIndex(structures).candidates('chr1',40,80)),2)
            self.assertFalse(in_exons(40,structures['g1'][1]));self.assertTrue(in_exons(40,structures['g2'][1]))
            fasta=d/'ref.fa';fasta.write_text('>chr1\n'+'A'*200+'\n');pysam.faidx(str(fasta))
            vcf=d/'calls.vcf';vcf.write_text('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=200>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDONOR\nchr1\t51\t.\tA\tG\t60\tPASS\t.\tGT:PS\t0|1:1\nchr1\t61\t.\tA\tG\t60\tPASS\t.\tGT:PS\t0|1:1\n')
            pysam.tabix_compress(str(vcf),str(vcf)+'.gz',force=True);pysam.tabix_index(str(vcf)+'.gz',preset='vcf',force=True)
            bam=d/'reads.bam'
            with pysam.AlignmentFile(str(bam),'wb',header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':200}]}) as f:
                r=pysam.AlignedSegment();r.query_name='outer_spliced';r.query_sequence='A'*40;r.reference_id=0;r.reference_start=0;r.mapping_quality=60;r.cigartuples=[(0,20),(3,80),(0,20)];r.query_qualities=pysam.qualitystring_to_array('I'*40);f.write(r)
                for name,flag,quality,bases in [('h1',0,30,'AA'),('h2_reverse',16,30,'GG'),('tie',0,30,'AG'),('low',0,5,'AA'),('secondary',256,30,'AA'),('supplementary',2048,30,'AA'),('missing_bq',0,None,'AA')]:
                    r=pysam.AlignedSegment();r.query_name=name;r.flag=flag;seq=list('A'*40);seq[10],seq[20]=bases;r.query_sequence=''.join(seq);r.reference_id=0;r.reference_start=40;r.mapping_quality=60;r.cigartuples=[(0,40)]
                    if quality is not None:r.query_qualities=[quality]*40
                    f.write(r)
            pysam.index(str(bam))
            out=d/'out'
            cmd=[sys.executable,'-m','hapbench.wgs_haplotag','--bam',str(bam),'--vcf',str(vcf)+'.gz','--fasta',str(fasta),'--gtf',str(gtf),'--scotch-root',root,'--out',str(out),'--sample-id','TEST','--donor-id','DONOR','--tissue','test','--site-audit','--marker-qc']
            result=subprocess.run(cmd,capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr+result.stdout)
            with open(out/'gene_counts.tsv') as f:counts={r['gene_id']:r for r in csv.DictReader(f,delimiter='\t')}
            self.assertEqual(int(counts['g2']['n_total']),5)
            self.assertEqual(int(counts['g2']['n_H1']),1);self.assertEqual(int(counts['g2']['n_H2']),1)
            self.assertEqual(int(counts['g2']['n_hap_unassigned']),3)
            self.assertEqual(int(counts['g1']['n_total']),1);self.assertEqual(int(counts['g1']['n_H1']),0)
            self.assertEqual(float(counts['g2']['phasable_fraction']),.4)
            self.assertEqual(int(counts['g1']['library_size']),6)
            with gzip.open(out/'read_assignments.tsv.gz','rt') as f:reads={r['qname']:r for r in csv.DictReader(f,delimiter='\t')}
            self.assertEqual(reads['h2_reverse']['haplotype'],'H2')
            self.assertEqual(reads['h1']['gene_id'],'g2')
            self.assertEqual(json.loads((out/'run.json').read_text())['status'],'complete')
            self.assertTrue(json.loads((out/'marker_qc/run.json').read_text())['baseline_reproduced'])
            with open(out/'marker_qc/gene_counts.tsv') as f:stages=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(len(stages),6)
            self.assertTrue(all(int(r['library_size'])==6 for r in stages))
            # Two-chromosome serial/array equivalence, including a no-VCF-marker shard.
            fasta2=d/'ref2.fa';fasta2.write_text('>chr1\n'+'A'*200+'\n>chr2\n'+'A'*100+'\n');pysam.faidx(str(fasta2))
            gtf2=d/'genes2.gtf';gtf2.write_text(gtf.read_text()+'chr2\tx\tgene\t1\t20\t.\t+\t.\tgene_id "g3"; gene_name "THIRD";\nchr2\tx\texon\t1\t20\t.\t+\t.\tgene_id "g3"; gene_name "THIRD"; transcript_id "g3t";\n')
            bam2=d/'reads2.bam'
            with pysam.AlignmentFile(str(bam2),'wb',header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':200},{'SN':'chr2','LN':100}]}) as f:
                with pysam.AlignmentFile(str(bam),'rb') as src:
                    for r in src:f.write(r)
                r=pysam.AlignedSegment();r.query_name='third';r.query_sequence='A'*20;r.reference_id=1;r.reference_start=0;r.mapping_quality=60;r.cigartuples=[(0,20)];r.query_qualities=[30]*20;f.write(r)
            pysam.index(str(bam2))
            serial=d/'serial';cmd2=cmd.copy()
            for option,value in [('--bam',bam2),('--fasta',fasta2),('--gtf',gtf2),('--out',serial)]:cmd2[cmd2.index(option)+1]=str(value)
            r=subprocess.run(cmd2,capture_output=True,text=True);self.assertEqual(r.returncode,0,r.stderr+r.stdout)
            array=d/'array';common=cmd2[3:];common=common[:common.index('--site-audit')]
            common[common.index('--out')+1]=str(array)
            r=subprocess.run([sys.executable,'-m','hapbench.haplotag_array','prepare']+common,capture_output=True,text=True)
            self.assertEqual(r.returncode,0,r.stderr+r.stdout)
            manifest=array/'manifest.json'
            for i in range(2):
                r=subprocess.run([sys.executable,'-m','hapbench.haplotag_array','worker','--manifest',str(manifest),'--index',str(i)],capture_output=True,text=True)
                self.assertEqual(r.returncode,0,r.stderr+r.stdout)
            r=subprocess.run([sys.executable,'-m','hapbench.haplotag_array','merge','--manifest',str(manifest)],capture_output=True,text=True)
            self.assertEqual(r.returncode,0,r.stderr+r.stdout)
            for name in ['gene_counts.tsv','marker_qc/gene_counts.tsv']:
                def table(path):
                    with open(path) as f:return sorted(list(csv.DictReader(f,delimiter='\t')),key=lambda r:(r['gene_id'],r.get('stage','')))
                self.assertEqual(table(serial/name),table(array/'merged'/name))


if __name__=='__main__':unittest.main()
