import unittest
import numpy as np
import pandas as pd
from hapbench.correlation_ratios import add_ratios

class RatioTests(unittest.TestCase):
    def test_equation_direction_sign_and_zeros(self):
        x=pd.DataFrame({'lr_r_average':[.2,-.2,0,.2], 'lr_r_contrast':[.4,.4,.4,0],
                        'sr_r_average':[.4]*4,'sr_r_contrast':[.4]*4})
        r=add_ratios(x)
        self.assertAlmostEqual(r.lr_ratio_A2_over_D2.iloc[0],.25)
        self.assertAlmostEqual(r.paired_log2_ratio_lr_over_sr.iloc[0],-2)
        self.assertFalse(r.lr_both_positive.iloc[1])
        self.assertAlmostEqual(r.lr_ratio_A2_over_D2.iloc[1],.25)
        self.assertEqual(r.lr_ratio_A2_over_D2.iloc[2],0)
        self.assertTrue(np.isnan(r.lr_log2_ratio_A2_over_D2.iloc[2]))
        self.assertTrue(np.isnan(r.lr_ratio_A2_over_D2.iloc[3]))
        self.assertEqual(r.lr_ratio_status.iloc[3],'zero_denominator')

if __name__=='__main__':unittest.main()
