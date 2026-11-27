import unittest
import pandas as pd
from hapbench.average_depth import average_metrics

class AverageDepthTests(unittest.TestCase):
    def test_average_only_ignores_allelic_endpoints(self):
        rows=pd.DataFrame(dict(sample_id=['s1','s2','s3'],donor_id=['d1','d2','d3'],
            tissue=['t']*3,gene_id=['g']*3,lr_average=[1.,2.,3.],sr_average=[3.,2.,1.],
            predicted_average=[1.,2.,3.],observed_contrast=[0.]*3,predicted_contrast=[0.]*3))
        result=average_metrics(rows).iloc[0]
        self.assertEqual(result.exclusion_reason,'')
        self.assertAlmostEqual(result.r_lr_average,1.)
        self.assertAlmostEqual(result.r_sr_average,-1.)
        self.assertAlmostEqual(result.gap_sr_minus_lr,-2.)

if __name__=='__main__':unittest.main()
