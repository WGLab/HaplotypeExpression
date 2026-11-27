from argparse import Namespace
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from hapbench.linear import allele_pair, load_weights, run, score, vcf_calls


def weight(pos=0, effect='T', beta=-2):
    return dict(chrom='chr1', pos=pos, ref='C', alt='T', effect=effect, weight=beta)


class LinearTests(unittest.TestCase):
    def test_signed_scores_diploid_and_swap(self):
        weights = [weight(), weight(1, 'C', 3)]
        calls = {('chr1', 0): [dict(ref='C', alt='T', gt='1|0')],
                 ('chr1', 1): [dict(ref='C', alt='T', gt='0/0')]}
        got = score(weights, calls)
        self.assertEqual((got['score_H1'], got['score_H2']), (1, 3))
        self.assertEqual(got['score_H1']+got['score_H2'], -2*1+3*2)
        self.assertEqual((got['predicted_average'], got['predicted_contrast']), (2, -2))
        calls['chr1', 0][0]['gt'] = '0|1'
        swapped = score(weights, calls)
        self.assertEqual((swapped['predicted_average'], swapped['predicted_contrast']), (2, 2))
        negative = score([weight()], {('chr1', 0): [dict(ref='C', alt='T', gt='1/1')]})
        self.assertEqual((negative['score_H1'], negative['score_H2']), (-2, -2))

    def test_absence_is_not_homref_or_partial_score(self):
        got = score([weight(), weight(1)], {('chr1', 0): [dict(ref='C', alt='T', gt='0/0')]})
        self.assertEqual(got['n_matched'], 1)
        self.assertEqual(got['predicted_average'], '')
        self.assertEqual(json.loads(got['missing_reasons']), {'absent_record': 1})

    def test_invalid_calls_and_multiallelic(self):
        cases = [('0/1', 'T', 'unphased_het'), ('./.', 'T', 'missing_or_nondiploid_gt'),
                 ('2|0', 'T', 'invalid_gt'), ('1|2', 'T,A', 'other_alt_genotype')]
        for gt, alt, reason in cases:
            with self.subTest(gt=gt):
                self.assertEqual(allele_pair(weight(), [dict(ref='C', alt=alt, gt=gt)])[1], reason)
        self.assertEqual(allele_pair(weight(), [dict(ref='C', alt='A,T', gt='2|0')])[0], ('T', 'C'))
        self.assertEqual(allele_pair(weight(), [dict(ref='C', alt='T', gt='0|1'),
                                               dict(ref='C', alt='T', gt='1|0')])[1], 'conflicting_records')

    def test_end_to_end_sqlite_and_explicit_calls(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            with sqlite3.connect(p/'liver.db') as db:
                db.execute('CREATE TABLE weights (gene TEXT, varID TEXT, ref_allele TEXT, eff_allele TEXT, weight REAL)')
                db.execute('INSERT INTO weights VALUES (?,?,?,?,?)', ('ENSG1.1','chr1_1_C_T_b38','C','T',-2))
                db.execute('INSERT INTO weights VALUES (?,?,?,?,?)', ('ENSG1.1','chr1_2_C_T_b38','T','C',3))
            (p/'keys.tsv').write_text('sample_id\tdonor_id\tgene_id\ttissue\ns1\td1\tENSG1\tLiver\ns2\td2\tENSG1\tLiver\ns3\td1\tENSG2\tLiver\ns4\td1\tENSG1\tLung\n')
            (p/'models.tsv').write_text('tissue\tdb_path\nLiver\tliver.db\n')
            (p/'gt.tsv').write_text('donor_id\tchrom\tpos\tref\talt\tgt\nd1\tchr1\t0\tC\tT\t1|0\nd1\tchr1\t1\tC\tT\t0/0\n')
            args = Namespace(keys=str(p/'keys.tsv'), models=str(p/'models.tsv'), genotypes=str(p/'gt.tsv'),
                             vcf=None, bcftools='bcftools', strip_gene_version=True, out=str(p/'out'))
            rows = run(args)
            self.assertEqual(len(rows), 4)
            by_sample = {r['sample_id']:r for r in rows}
            self.assertEqual(by_sample['s1']['predicted_contrast'], -2)
            self.assertEqual(by_sample['s2']['qc_status'], 'unavailable')
            self.assertIn('no_gene_model', by_sample['s3']['missing_reasons'])
            self.assertIn('no_tissue_model', by_sample['s4']['missing_reasons'])
            self.assertEqual(json.loads((p/'out/run.json').read_text())['complete_pairs'], 1)
            with self.assertRaises(FileExistsError):
                run(args)
            with sqlite3.connect(p/'liver.db') as db:
                db.execute("UPDATE weights SET eff_allele='A'")
            with self.assertRaises(ValueError):
                load_weights(p/'liver.db', {'ENSG1'}, True)

    def test_vcf_query_coordinate_conversion_and_failure(self):
        def fake(command, stdout, stderr, text):
            self.assertEqual(Path(command[3]).read_text(), 'chr1\t0\t1\n')
            self.assertIn('d1', command)
            stdout.write('chr1\t1\tC\tT\t0|1\n')
            return Namespace(returncode=0)
        with patch('hapbench.linear.subprocess.run', side_effect=fake):
            calls = vcf_calls('x.vcf.gz', 'd1', {('chr1', 0)}, 'bcftools')
        self.assertEqual(score([weight()], calls)['predicted_contrast'], 2)
        with patch('hapbench.linear.subprocess.run', return_value=Namespace(returncode=1)):
            with self.assertRaises(RuntimeError):
                vcf_calls('x.vcf.gz', 'd1', {('chr1', 0)}, 'bcftools')


if __name__ == '__main__':
    unittest.main()
