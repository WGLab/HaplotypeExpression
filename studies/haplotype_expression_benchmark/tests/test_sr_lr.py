import unittest

from hapbench.sr_lr import classify_orientation, contrast, match_sample, orient_sr, parse_ab, specimen_key


class MatchTests(unittest.TestCase):
    SR = {'GTEX-A-0326-SM-X1': 'Liver', 'GTEX-A-0011-R11b-SM-X2': 'Brain - Cerebellar Hemisphere',
          'GTEX-A-0011-R10a-SM-X3': 'Brain - Frontal Cortex (BA9)', 'GTEX-B-0426-SM-Y1': 'Lung',
          'GTEX-B-0526-SM-Y2': 'Lung', 'GTEX-C-0226-SM-Z1': 'Liver'}

    def test_levels(self):
        self.assertEqual(match_sample('GTEX-A-0326-SM-X1', 'GTEX-A', 'Liver', self.SR)[1], 'same_aliquot')
        self.assertEqual(match_sample('GTEX-A-0011-R11B-SM-Q', 'GTEX-A', 'Brain-CerebellarHemisphere', self.SR)[:2],
                         ('GTEX-A-0011-R11b-SM-X2', 'same_specimen'))
        self.assertEqual(match_sample('GTEX-C-0926-SM-Q', 'GTEX-C', 'Liver', self.SR)[1], 'donor_tissue_only')

    def test_ambiguous_and_missing(self):
        self.assertEqual(match_sample('GTEX-B-0726-SM-Q', 'GTEX-B', 'Lung', self.SR)[:2], ('', 'unresolved'))
        self.assertEqual(match_sample('GTEX-D-0726-SM-Q', 'GTEX-D', 'Lung', self.SR)[:2], ('', 'unmatched'))

    def test_specimen_key_requires_sm(self):
        with self.assertRaises(ValueError):
            specimen_key('GTEX-A-0326')


class OrientationTests(unittest.TestCase):
    def test_classify(self):
        self.assertEqual(classify_orientation(10, 0)[0], 'same')
        self.assertEqual(classify_orientation(1, 19)[0], 'flipped')
        self.assertEqual(classify_orientation(6, 4)[0], 'conflicting')
        self.assertEqual(classify_orientation(0, 0), ('unresolved', 0, None))

    def test_flip_reverses_contrast_and_unresolved_is_empty(self):
        a, b = parse_ab('30|10')
        same = contrast(*orient_sr(a, b, 'same'))
        flipped = contrast(*orient_sr(a, b, 'flipped'))
        self.assertAlmostEqual(same, -flipped)
        self.assertEqual(orient_sr(a, b, 'conflicting'), (None, None))
        self.assertIsNone(contrast(None, None))


if __name__ == '__main__':
    unittest.main()
