import argparse
import csv
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

STUDY = Path(__file__).resolve().parents[1]


def module(name):
    spec = importlib.util.spec_from_file_location(name, STUDY/'scripts'/f'{name}.py')
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


keys = module('prepare_mage_keys')
ag = module('predict_alphagenome')
downloads = module('mage_download')


class MageTests(unittest.TestCase):
    def test_ag_metadata(self):
        with open(STUDY.parents[1]/'refs/ag_rna_seq_track_metadata.csv') as f:
            metadata = {r['']: r for r in csv.DictReader(f)}
        with open(STUDY/'config/mage/ag_track_map.tsv') as f:
            mage = next(csv.DictReader(f, delimiter='\t'))
        ag.validate_track(mage, metadata[mage['track_ids']])
        with self.assertRaises(ValueError):
            ag.validate_track(mage, metadata['133'])  # stranded, total RNA
        with open(STUDY/'config/ag_track_map.tsv') as f:
            for r in csv.DictReader(f, delimiter='\t'):
                ag.validate_track(r, metadata[r['track_ids']])

    def write_labels(self, root, rows):
        columns = ['donor_id','sample_id','gene_id','n_H1','n_H2','total_cpm',
                   'phase_status','phase_evidence']
        with open(root/'input.tsv', 'w') as f:
            writer = csv.writer(f, delimiter='\t')
            writer.writerow(columns)
            writer.writerows(rows)
        (root/'audit.md').write_text('Synthetic test: known H1/H2 mapping.')
        return argparse.Namespace(labels=str(root/'input.tsv'),phase_audit=str(root/'audit.md'),
            out=str(root/'out'),min_depth=20,min_donors=2,shards=3)

    def test_keys_phase_depth_and_shared_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rows = [[d,d,g,10,10,2,'wgs_aligned','fixture']
                    for d in ['D1','D2','NA12878'] for g in ['G1','G2']]
            rows += [['D3','D3','G1',20,20,3,'arbitrary_AB',''],
                     ['D4','D4','G1',1,1,3,'wgs_aligned','fixture']]
            args = self.write_labels(root,rows)
            keys.run(args)
            manifest = json.loads((root/'out/manifest.json').read_text())
            self.assertEqual((manifest['n_keys'],manifest['n_donors']), (4,2))
            self.assertEqual(manifest['exclusions'],
                dict(excluded_donor=2,phase_unverified=1,allelic_depth=1))
            with open(root/'out/keys.tsv') as f:
                expected = list(csv.DictReader(f,delimiter='\t'))
            shards = []
            for path in sorted((root/'out/shards').glob('*.tsv')):
                with open(path) as f:
                    shards.extend(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(sorted(map(str,expected)),sorted(map(str,shards)))

    def test_duplicate_donor_gene_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            row = ['D1','D1','G1',20,20,3,'wgs_aligned','fixture']
            args = self.write_labels(root,[row,row])
            with self.assertRaisesRegex(ValueError,'Duplicate'):
                keys.run(args)
            self.assertFalse((root/'out').exists())

    def test_download_checksum_failure_not_published(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'source').write_bytes(b'test bytes')
            manifest = root/'catalog.json'
            manifest.write_text(json.dumps({'assets':[{'asset_id':'fixture',
                'url':(root/'source').as_uri(),'checksum':'md5:bad'}]}))
            with self.assertRaisesRegex(ValueError,'checksum mismatch'):
                downloads.fetch(manifest,['fixture'],root/'downloads')
            self.assertFalse((root/'downloads/fixture').exists())


if __name__ == '__main__':
    unittest.main()
