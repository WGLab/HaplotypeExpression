import unittest
import numpy as np
import pandas as pd
from hapbench.phase_filter_evaluate import sr_majority_agreement

class PhaseFilterTests(unittest.TestCase):
    def test_flipped_phase_has_high_agreement(self):
        actual=sr_majority_agreement(pd.Series([.98,.02,1,0,.5]))
        np.testing.assert_allclose(actual,[.98,.98,1,1,.5])
    def test_invalid_score_rejected(self):
        with self.assertRaises(ValueError):sr_majority_agreement(pd.Series([1.2]))

class ExportPhaseScoresTests(unittest.TestCase):
    def test_only_contributing_blocks_and_minimum_score(self):
        from hapbench.export_phase_scores import aggregate
        from hapbench.la_light import SEP
        rows=[]
        for block,depth,phi,qc in [('1',10,.8,''),('2',30,1,'low_allelic_depth'),('3',100,.1,'low_phase_agreement')]:
            rows.append(dict(sample_id='s',gene_id='g'+SEP+block,n_phasable=str(depth),phi_g=str(phi),
                             n_anchors='2',effective_anchors='1.5',n_H1=str(depth*.6),n_H2=str(depth*.4),qc_reasons=qc))
        r=aggregate(rows)[0]
        self.assertEqual(r['lr_kept_n_blocks'],2)
        self.assertEqual(r['lr_kept_min_phi'],.8)
        self.assertAlmostEqual(r['lr_kept_depth_weighted_phi'],.95)
        self.assertEqual(r['lr_kept_depth'],40)

    def test_score_join_rejects_other_labels_and_preserves_missing(self):
        from hapbench.phase_filter_evaluate import attach_lr_scores
        rows=pd.DataFrame(dict(sample_id=['s','s'],gene_id=['g','missing'],
                               n_H1=[24.,12.],n_H2=[16.,8.],phasable_depth=[40.,20.]))
        scores=pd.DataFrame(dict(sample_id=['s'],gene_id=['g'],lr_kept_min_phi=[.95],
                                 lr_kept_min_anchors=[2],lr_kept_depth=[40.],lr_n_H1=[24.],lr_n_H2=[16.]))
        result=attach_lr_scores(rows,scores)
        self.assertEqual(len(result),2)
        self.assertTrue(np.isnan(result.lr_kept_min_phi.iloc[1]))
        scores['lr_n_H1']=23
        with self.assertRaisesRegex(ValueError,'different labels'):attach_lr_scores(rows,scores)


if __name__=='__main__':unittest.main()
