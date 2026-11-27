import unittest
import numpy as np
import pandas as pd
from hapbench.gene_evaluate import BINS, COLS, fraction_bin, gene_metrics


class GeneEvaluationTests(unittest.TestCase):
    def rows(self):
        return pd.DataFrame(dict(
            gene_id=['g']*5, tissue=['a','a','b','b','singleton'],
            donor_id=['d1','d2','d1','d2','d3'], sample_id=['a1','a2','b1','b2','s'],
            observed_average=[10,14,20,28,999], predicted_average=[2,6,30,38,-999],
            observed_contrast=[1,3,10,16,100], predicted_contrast=[9,7,20,14,200],
            phasable_frac=[.25,.5,.75,1,.2], phasable_depth=[20]*5))

    def test_bin_boundaries(self):
        self.assertEqual(list(fraction_bin(pd.Series([0,.25,.250001,.5,.500001,.75,.750001,1]))),
                         [BINS[0],BINS[0],BINS[1],BINS[1],BINS[2],BINS[2],BINS[3],BINS[3]])
        self.assertEqual(list(fraction_bin(pd.Series([.25+1e-16,.5+1e-16,.75+1e-16]))), BINS[:3])

    def test_centering_without_scaling_and_singleton_exclusion(self):
        metrics, rows = gene_metrics(self.rows())
        for col in COLS:
            self.assertTrue(np.allclose(rows.groupby('tissue')[col+'_centered'].mean().dropna(),0))
        self.assertEqual(list(rows.observed_average_centered.iloc[:4]),[-2,2,-4,4])
        self.assertTrue(np.isnan(rows.observed_average_centered.iloc[-1]))
        r=metrics.iloc[0]
        self.assertEqual(r.n_rows,4)
        self.assertEqual(r.n_within_group_dimensions,2)
        self.assertAlmostEqual(r.r_average,1)
        self.assertAlmostEqual(r.r_contrast,-1)
        self.assertAlmostEqual(r.delta_r,-2)

    def test_selection_recomputes_eligibility(self):
        r,_=gene_metrics(self.rows().iloc[[0,1,2]])
        self.assertEqual(r.iloc[0].n_within_group_dimensions,1)
        self.assertTrue(np.isnan(r.iloc[0].delta_r))

    def test_constant_prediction_undefined(self):
        data=self.rows()
        data['predicted_average']=3
        r,_=gene_metrics(data)
        self.assertEqual(r.iloc[0].exclusion_reason,'zero_residual_variance')

    def test_float_roundoff_is_not_predictive_variance(self):
        data = self.rows().iloc[:3].copy()
        data['tissue'] = 'a'
        data['donor_id'] = ['d1','d2','d3']
        data['predicted_average'] = -.022040000000000004
        r,_ = gene_metrics(data)
        self.assertEqual(r.iloc[0].exclusion_reason,'zero_residual_variance')

    def test_small_score_units_preserve_correlation(self):
        data=self.rows()
        data['predicted_average'] *= 1e-20
        r,_=gene_metrics(data)
        self.assertAlmostEqual(r.iloc[0].r_average,1)

    def test_bootstrap_repeats_do_not_invent_independent_donors(self):
        r,_=gene_metrics(self.rows(), {'d1':3, 'd2':0, 'd3':1})
        self.assertEqual(r.iloc[0].n_within_group_dimensions,0)

    def test_weighted_centering(self):
        _,rows=gene_metrics(self.rows(), {'d1':2,'d2':1,'d3':1})
        for _, group in rows[rows.used_in_correlation].groupby('tissue'):
            w=group.donor_id.map({'d1':2,'d2':1})
            self.assertAlmostEqual(float((group.observed_average_centered*w).sum()),0)


if __name__ == '__main__':
    unittest.main()
