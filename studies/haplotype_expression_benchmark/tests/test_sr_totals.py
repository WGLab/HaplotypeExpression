import csv
import gzip
import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
from hapbench.sr_totals import extract
from hapbench.sr_lr_evaluate import compare


class SRTotalsTests(unittest.TestCase):
    def test_full_gene_denominator_and_par_y(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/'reads.gct').write_text('#1.2\n3\t2\nName\tDescription\ts1\ts2\nENSG1.1\tx\t10\t5\nENSG2.2\ty\t30\t8\nENSG1.1_PAR_Y\tz\t60\t4\n')
            (p/'match.tsv').write_text('lr_sample_id\tsr_sample_id\tmatch_level\nl1\ts1\tsame_specimen\n')
            extract(p/'reads.gct',p/'match.tsv',p/'out')
            rows=pd.read_csv(p/'out/sr_total_counts.tsv.gz',sep='\t')
            self.assertEqual(list(rows.gene_id),['ENSG1','ENSG2','ENSG1_PAR_Y'])
            self.assertTrue((rows.library_size==100).all())
            self.assertAlmostEqual(rows.iloc[0].observed_average,np.log2(100001))
            self.assertEqual(set(rows.sr_sample_id),{'s1'})

    def test_missing_sample_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/'reads.gct').write_text('#1.2\n1\t1\nName\tDescription\ts1\nENSG1.1\tx\t10\n')
            (p/'match.tsv').write_text('lr_sample_id\tsr_sample_id\tmatch_level\nl1\ts2\tsame_specimen\n')
            with self.assertRaisesRegex(ValueError,'Missing SR samples'):
                extract(p/'reads.gct',p/'match.tsv',p/'out')

    def test_four_endpoints_same_gene_selection(self):
        r=pd.DataFrame(dict(gene_id=['g']*3,tissue=['t']*3,donor_id=['d1','d2','d3'],
                            sample_id=['s1','s2','s3'],phasable_frac=[.5]*3,phasable_depth=[30]*3,
                            observed_average=[1,2,3],predicted_average=[3,2,1],
                            observed_contrast=[1,2,3],predicted_contrast=[1,2,3],
                            sr_average=[3,2,1],sr_log2_contrast=[3,2,1]))
        v=compare(r).iloc[0]
        self.assertTrue(v.paired_all_four)
        self.assertAlmostEqual(v.lr_r_average,-1)
        self.assertAlmostEqual(v.lr_r_contrast,1)
        self.assertAlmostEqual(v.sr_r_average,1)
        self.assertAlmostEqual(v.sr_r_contrast,-1)
        r['sr_average']=0
        self.assertFalse(compare(r).iloc[0].paired_all_four)


if __name__=='__main__':unittest.main()
