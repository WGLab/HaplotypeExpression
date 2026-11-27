import unittest
import numpy as np
import pandas as pd
from hapbench.sr_fraction_audit import proxies

class FractionAuditTests(unittest.TestCase):
    def test_incompatible_units_not_clipped_or_subtracted(self):
        p=proxies(pd.Series([10.,30.,0.,2.]),pd.Series([100.,20.,10.,0.]))
        self.assertAlmostEqual(p.sr_informative_per_read_end_proxy.iloc[0],.1)
        self.assertAlmostEqual(p.sr_approx_fragment_fraction_2x_proxy.iloc[0],.2)
        self.assertEqual(p.sr_informative_per_read_end_proxy.iloc[1],1.5)
        self.assertTrue(p.raw_proxy_gt1.iloc[1])
        self.assertEqual(p.sr_informative_per_read_end_proxy.iloc[2],0)
        self.assertTrue(np.isnan(p.sr_informative_per_read_end_proxy.iloc[3]))
        self.assertNotIn('sr_nonphasable_fragments',p)

if __name__=='__main__':unittest.main()
