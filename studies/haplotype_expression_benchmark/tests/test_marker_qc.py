import math
import unittest
from collections import Counter
from hapbench.marker_qc import analyze_gene, homopolymer_at


class MarkerQCTests(unittest.TestCase):
    def analyze(self,reads,stats=None):
        return analyze_gene(reads,stats or {},math.log(99),.8)

    def test_one_dominant_site_and_total_preservation(self):
        reads=[(str(i),[(1,1,30,'chr1')]) for i in range(60)]
        reads += [('h1_'+str(i),[(2,1,30,'chr1'),(3,1,30,'chr1')]) for i in range(20)]
        reads += [('h2_'+str(i),[(2,2,30,'chr1'),(3,2,30,'chr1')]) for i in range(20)]
        r=self.analyze(reads)
        self.assertEqual(r['status'],'single_influential')
        self.assertEqual(r['loso_mask'],{1})
        self.assertEqual(r['stages']['baseline']['p'],.8)
        self.assertEqual(r['stages']['loso_015']['p'],.5)
        self.assertEqual(r['stages']['loso_015']['unassigned'],60)
        for v in r['stages'].values():self.assertEqual(v['H1']+v['H2']+v['unassigned'],100)

    def test_hp_del_mask_and_minimum_coverage(self):
        reads=[(str(i),[(1,1,30,'chr1')]) for i in range(20)]
        stats={1:Counter(coverage=20,deletions=3,homopolymer=4)}
        r=self.analyze(reads,stats)
        self.assertEqual(r['hp_mask'],{1})
        self.assertEqual(r['stages']['marker_qc']['unassigned'],20)
        stats[1]['coverage']=19
        self.assertEqual(self.analyze(reads,stats)['hp_mask'],set())

    def test_multiple_influential_not_automatically_masked(self):
        reads=[('a'+str(i),[(1,1,30,'p')]) for i in range(30)]
        reads += [('b'+str(i),[(2,2,30,'p')]) for i in range(30)]
        reads += [('c'+str(i),[(3,1 if i%2 else 2,30,'p')]) for i in range(20)]
        r=self.analyze(reads)
        self.assertEqual(r['status'],'multiple_influential')
        self.assertFalse(r['loso_mask'])

    def test_phase_blocks_never_loso_combined(self):
        reads=[(str(i),[(1,1,30,'p'),(2,1,30,'p'),(3,1,30,'q')]) for i in range(30)]
        r=self.analyze(reads)
        self.assertEqual(r['status'],'multiple_phase_sets')
        self.assertFalse(r['loso_mask'])
        self.assertTrue(all(not x['eligible'] for x in r['trials']))

    def test_homopolymer_spans_variant(self):
        self.assertEqual(homopolymer_at('CCAA','A','AACT'),5)
        self.assertEqual(homopolymer_at('CCAA','G','AACT'),1)


if __name__=='__main__':unittest.main()
