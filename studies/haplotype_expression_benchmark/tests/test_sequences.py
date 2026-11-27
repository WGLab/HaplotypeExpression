import importlib.util
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'scripts/prepare_haplotype_sequences.py'
spec = importlib.util.spec_from_file_location('sequence_wrapper', SCRIPT)
seq = importlib.util.module_from_spec(spec)
spec.loader.exec_module(seq)


def variant(pos=1, ref='C', alt='A', h1=1, h2=0):
    return SimpleNamespace(chrom='chr1', pos=pos, ref=ref, alt=alt, hap1=h1, hap2=h2)


class SequenceTests(unittest.TestCase):
    def test_multiallelic_order_and_swap(self):
        a, b = variant(), variant(alt='T', h1=0, h2=1)
        for records in ([a, b], [b, a]):
            h1, h2, stats = seq.build_pair('ACGT', 0, 'chr1', records)
            self.assertEqual((h1, h2), ('AAGT', 'ATGT'))
            self.assertEqual(stats['multiallelic_positions'], 1)
        a.hap1, a.hap2 = a.hap2, a.hap1
        b.hap1, b.hap2 = b.hap2, b.hap1
        self.assertEqual(seq.build_pair('ACGT', 0, 'chr1', [a, b])[:2], ('ATGT', 'AAGT'))

    def test_homozygous_and_no_variants(self):
        self.assertEqual(seq.build_pair('ACGT', 0, 'chr1', [])[:2], ('ACGT', 'ACGT'))
        self.assertEqual(seq.build_pair('ACGT', 0, 'chr1', [variant(h2=1)])[:2], ('AAGT', 'AAGT'))

    def test_bad_variants_fail(self):
        cases = [[variant(ref='G')], [variant(pos=4)],
                 [variant(alt='AA')], [variant(h1=2)],
                 [variant(), variant(alt='T')],
                 [variant(), variant(h1=0, h2=1)]]
        for records in cases:
            with self.subTest(records=records), self.assertRaises(ValueError):
                seq.build_pair('ACGT', 0, 'chr1', records)

    def test_window_strand_and_models(self):
        for strand, center in [('+', 100), ('-', 299)]:
            gene = seq.GeneModel('g', 'chr1', strand, 100, 300)
            for model, size in [('borzoi', 524288), ('enformer', 196608), ('alphagenome', 131072)]:
                lo, hi = seq.window(gene, model)
                self.assertEqual((hi-lo, lo+size//2), (size, center))
        gene = seq.GeneModel('g', 'chr1', '+', 100, 600100)
        self.assertEqual(seq.window(gene, 'alphagenome')[1] - seq.window(gene, 'alphagenome')[0], 1048576)
        self.assertEqual(seq.window(gene, 'alphagenome', 524288)[1] - seq.window(gene, 'alphagenome', 524288)[0], 524288)

    def test_gtf_ids_coordinates_and_padding(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            gtf = p/'genes.gtf'
            gtf.write_text('chr1\ttest\tgene\t2\t4\t.\t-\t.\tgene_id "ENSG1.2";\n')
            g = seq.gene_models(gtf, {'ENSG1.2'})['ENSG1.2']
            self.assertEqual((g.gene_start, g.gene_end, g.tss), (1, 4, 3))
            with self.assertRaises(ValueError):
                seq.gene_models(gtf, {'ENSG1'})
            self.assertIn('ENSG1', seq.gene_models(gtf, {'ENSG1'}, True))
            fa = p/'ref.fa'
            fa.write_text('>chr1\nACGT\n')
            Path(str(fa)+'.fai').write_text('chr1\t4\t6\t4\t5\n')
            with seq.FastaReader(str(fa)) as reader:
                ref = reader.fetch('chr1', -2, 6)
            self.assertEqual(ref, 'NNACGTNN')
            self.assertEqual(seq.build_pair(ref, -2, 'chr1', [variant()])[:2], ('NNAAGTNN', 'NNACGTNN'))


if __name__ == '__main__':
    unittest.main()
