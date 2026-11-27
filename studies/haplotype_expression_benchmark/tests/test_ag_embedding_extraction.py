import importlib.util
from pathlib import Path
import unittest
import numpy as np

p=Path(__file__).resolve().parents[1]/'scripts/extract_ag_haplotype_embeddings.py'
spec=importlib.util.spec_from_file_location('extract',p)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)


class ExtractionTests(unittest.TestCase):
    def test_track_cancellation_and_gene_mask(self):
        ref=np.array([10.,10.,100.]);hap=np.array([12.,8.,200.])
        z=m.summarize_track(ref,hap,np.array([True,True,False]))
        self.assertEqual(z['hap_ref_log2fc'],0.)
        self.assertEqual(z['exon_delta_abs_sum'],4.)
        self.assertEqual(z['exon_cancellation'],1.)
        self.assertEqual(z['prediction_HAP'],20.)

    def test_signed_effect_and_no_change(self):
        mask=np.ones(3,bool);x=np.ones(3)
        self.assertGreater(m.summarize_track(x,2*x,mask)['hap_ref_log2fc'],0)
        self.assertLess(m.summarize_track(2*x,x,mask)['hap_ref_log2fc'],0)
        self.assertIsNone(m.summarize_track(x,x,mask)['exon_cancellation'])

    def test_embedding_chunking_and_identical(self):
        ref=np.zeros((5,2),dtype=np.float32);hap=ref.copy();hap[3]=[3,4]
        np.testing.assert_array_equal(m.embedding_distance(ref,hap,chunk=2),[0,0,0,5,0])
        np.testing.assert_array_equal(m.embedding_distance(ref,ref),np.zeros(5))


if __name__=='__main__':unittest.main()
