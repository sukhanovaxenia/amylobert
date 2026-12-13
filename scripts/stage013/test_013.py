"""Test finalization integrity, explicit README history and tamper detection."""
from pathlib import Path
import hashlib,tempfile,unittest
import verify_013 as v

class Finalization(unittest.TestCase):
    def test_population_and_publication_inventory(self):
        _,r=v.validate_final_state()
        self.assertEqual((r['unique_records'],r['review_events'],r['defer'],r['proposed_exclusions']),(436,678,422,14))
        self.assertEqual(r['publication_files'],21)
        self.assertFalse(r['training_ready'])

    def test_manifest_detects_tampering(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);f=root/'README.md';f.write_text('historical documentation')
            manifest=root/'sums';manifest.write_text(hashlib.sha256(f.read_bytes()).hexdigest()+'  README.md\n')
            self.assertEqual(v.verify_manifest(root,manifest),{'README.md'})
            f.write_text('unexpected change')
            with self.assertRaises(ValueError):v.verify_manifest(root,manifest)

    def test_manifest_rejects_duplicate_and_unsafe_paths(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t);(root/'x').write_bytes(b'x');h=v.sha(root/'x');manifest=root/'sums'
            for content in [f'{h}  x\n{h}  x\n',f'{h}  ../x\n']:
                manifest.write_text(content)
                with self.assertRaises(ValueError):v.verify_manifest(root,manifest)

    def test_readme_history_is_separate_from_current_readme(self):
        root=v.ROOT;snapshot=root/v.FINAL/'input/README_before013.md'
        self.assertNotEqual(v.sha(snapshot),v.sha(root/'README.md'))
        self.assertIn('**После 013:',(root/'README.md').read_text())
        self.assertIn('RNLTKD',(root/v.FINAL/'CORRECTIONS.md').read_text())

if __name__=='__main__':
    unittest.main(verbosity=2)
