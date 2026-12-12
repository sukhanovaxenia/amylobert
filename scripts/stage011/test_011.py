"""No-fit controls for identity-based provenance, full population and reproducibility."""
import copy
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import common_011 as c
import provenance_011 as p
PROJECT=Path(os.environ.get('AMYLOBERT_PROJECT',c.read(c.PACKAGE/'input/baseline.json')['project_root']))


class Stage011(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory();cls.out=Path(cls.tmp.name)/'results'
        cls.summary=p.build(PROJECT,cls.out)
        cls.rows={x['record_id']:x for x in c.read(cls.out/'provenance_records.json')}

    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()

    def test_population_and_status_partition(self):
        s=self.summary
        self.assertEqual((s['records_release'],s['negative_records'],s['target_records']),(6533,3064,3040))
        self.assertEqual(s['status_counts'],{'resolved_source_or_assay_link':573,'ambiguous_candidate_link':15,'unlinked_no_local_provenance':2452})
        queue={r['record_id'] for r in c.read(PROJECT/'data/reviews/010/results/record_screen.json') if r['status']=='record_label_and_sequence_only_no_assay_link'}
        self.assertEqual(queue,set(self.rows));self.assertEqual(sum(s['status_counts'].values()),3040)
        self.assertEqual(s['source_db_counts'],{'CPAD':1113,'AmyLoad':1032,'WALTZ-DB':895})

    def test_exact_record_publication_examples(self):
        self.assertEqual(self.rows['CPAD_100']['source_identifiers'],['pmid:20154676'])
        self.assertEqual(self.rows['CPAD_1000']['source_identifiers'],['pmid:16537487'])
        self.assertNotIn('pmid:16537488',self.rows['CPAD_1000']['source_identifiers'])
        self.assertEqual(self.rows['CPAD_1011']['source_identifiers'],['pmid:12054816'])
        evidence=c.read(self.out/'source_evidence.json')
        for rid in ['CPAD_100','CPAD_1000','CPAD_1011']:
            self.assertTrue(any(x['record_id']==rid and x['table']=='catalogue_screen_030' and x['field']=='source_pmid' for x in evidence))

    def test_multiple_citations_not_resolved_by_choice(self):
        x=self.rows['CPAD_14']
        self.assertEqual(x['provenance_status'],'ambiguous_candidate_link')
        self.assertEqual(set(x['source_identifiers']),{'pmid:7827029','pmid:12215440'})
        self.assertFalse(x['source_and_passport_review_ready'])

    def test_parser_no_guessing_from_numbers_or_filenames(self):
        self.assertEqual(p.identifiers('7827029, 12215440'),['pmid:12215440','pmid:7827029'])
        self.assertEqual(p.identifiers('PMID: 20154676'),['pmid:20154676'])
        self.assertEqual(p.identifiers('https://doi.org/10.1038/NMETH.1432'),['doi:10.1038/nmeth.1432'])
        for value in ['Switch Lab','AALQSS.pdb','6CB9','incubation 20154676 minutes','PMID16537487?','DADLYL','']:
            self.assertEqual(p.identifiers(value),[],value)

    def test_sequence_parent_structure_links_never_resolve(self):
        for basis in ['exact_one_letter_sequence','shared_parent','co_mention','parent_link_records','model_filename']:
            e=[{'basis':basis,'raw_value':'20154676'}]
            self.assertEqual(p.resolve(e)[0],'unlinked_no_local_provenance')
        self.assertEqual(p.resolve([{'basis':'explicit_record_source_field','raw_value':'20154676'}])[0],'resolved_source_or_assay_link')
        self.assertEqual(p.resolve([], [{'basis':'exact_sequence','observation_id':'other_arm'}])[0],'unlinked_no_local_provenance')
        self.assertEqual(p.resolve([], [{'basis':'explicit_record_observation_key','observation_id':'checked_arm'}])[0],'resolved_source_or_assay_link')

    def test_existing_crosswalk_and_structure_traps(self):
        self.assertEqual(self.rows['AL_393']['provenance_status'],'unlinked_no_local_provenance')
        links=c.read(self.out/'parent_crosswalk_context.json')
        x=next(x for x in links if x['record_id']=='AL_393')
        self.assertEqual(x['linked_record_id'],'CPAD_1425');self.assertIn('pmid:16537487',x['target_source_ids'])
        self.assertFalse(x['used_for_provenance'])
        self.assertEqual(self.rows['WDB_AALQSS_5']['provenance_status'],'unlinked_no_local_provenance')
        rejected=c.read(self.out/'rejected_links.json')
        self.assertEqual(sum(x['kind']=='sequence_only_structural_link' for x in rejected),27)
        self.assertEqual(sum(x['kind']=='model_filename' for x in rejected),895)
        self.assertFalse(any(x['used_for_provenance'] for x in rejected))

    def test_sequence_statistics_are_diagnostic_only(self):
        self.assertEqual(self.summary['length_counts'],{'short_lt15':2926,'length15_49':114})
        self.assertEqual(self.summary['unique_sequence_strings_queue'],1119)
        self.assertEqual(self.summary['records_with_repeated_sequence_queue'],3020)
        for n,b in [(6,'short_lt15'),(14,'short_lt15'),(15,'length15_49'),(49,'length15_49'),(50,'length_ge50')]:self.assertEqual(p.stratum(n),b)
        # The resolver cannot see sequence, label, parent or model inputs.
        evidence={'basis':'explicit_record_source_field','raw_value':'20154676'}
        for seq in ['DADLYL','AAAAAA','W'*100]:
            e=dict(evidence,sequence=seq,label='positive',parent='invented',group='different')
            self.assertEqual(p.resolve([e]),p.resolve([evidence]))

    def test_source_review_not_assay_admission(self):
        queue=c.read(self.out/'source_review_queue.json');batches=c.read(self.out/'publication_batches.json')
        self.assertEqual((len(queue),len(batches)),(573,25))
        self.assertEqual(sum(b['record_count'] for b in batches),573)
        for row in self.rows.values():
            for k in ['primary_paper_verified','assayed_material_verified','negative_direct_endpoint_verified','arm_window_verified','group_independence_checked','pilot_admissible']:
                self.assertFalse(row[k])
            self.assertEqual(row['observation_ids'],[])
        self.assertTrue(any(b['local_paper_metadata_status']=='absent_not_an_access_verdict' for b in batches))
        self.assertEqual(self.summary['recovered_assay_links'],0)

    def test_all_release_objects_inspected(self):
        files=c.read(self.out/'release_file_inventory.json');db=c.read(self.out/'sqlite_inventory.json')
        self.assertEqual(len(files),21)
        self.assertEqual(sum(x['type']=='table' for x in db),53)
        self.assertEqual(sum(x['type']=='view' for x in db),19)
        self.assertEqual(next(x for x in files if x['file']=='records.tsv')['target_id_rows'],3040)
        self.assertEqual(next(x for x in files if x['file']=='features.tsv.gz')['target_id_rows'],3040)
        self.assertEqual(next(x for x in files if x['file']=='AmyloDB.html')['target_id_rows'],3040)
        self.assertEqual(next(x for x in db if x['object']=='catalogue_screen_030')['target_record_key_rows'],3040)

    def test_frozen_inputs_and_tamper_controls(self):
        self.assertEqual(c.verify(PROJECT),{'frozen_review_files':326,'old_code_files':33,'release_files':21})
        base=c.read(c.PACKAGE/'input/baseline.json');original=c.sha
        for field in ['frozen_review_files_sha256','old_code_sha256','release_sha256']:
            rel=next(iter(base[field]));root=PROJECT if field!='release_sha256' else PROJECT.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'
            with patch.object(c,'sha',side_effect=lambda path:'bad' if Path(path)==root/rel else original(path)):
                with self.assertRaises(ValueError):c.verify(PROJECT)

    def test_reproducibility_and_no_network_or_model_reads(self):
        original=p.read
        def guarded(path):
            if '/007/' in str(path):raise AssertionError('No model output read')
            return original(path)
        import socket
        with patch.object(p,'read',side_effect=guarded),patch.object(socket,'create_connection',side_effect=AssertionError('No network')):
            out=Path(self.tmp.name)/'repeat';p.build(PROJECT,out)
        expected={f.name:c.sha(f) for f in self.out.iterdir()}
        self.assertEqual(expected,{f.name:c.sha(f) for f in out.iterdir()})
        sealed=c.PACKAGE/'results'
        if sealed.exists():self.assertEqual(expected,{f.name:c.sha(f) for f in sealed.iterdir()})
        self.assertFalse(any(k in p.__dict__ for k in ['sklearn','torch','tensorflow']))

    def test_no_training_and_cohort_preserved(self):
        s=self.summary
        self.assertEqual((s['cohort_n'],s['positive'],s['conditional_negative']),(30,25,5))
        labels=c.read(PROJECT/'data/reviews/005/results/labels.json')
        self.assertEqual((len(labels),sum(x['model_label'] for x in labels)),(30,25))
        self.assertEqual(s['new_admissions'],0);self.assertFalse(s['training_ready']);self.assertFalse(s['model_fit_performed'])

    def test_protected_paths_and_manifests(self):
        with self.assertRaises(ValueError):p.build(PROJECT,PROJECT/'data/reviews/010/results')
        with self.assertRaises(ValueError):p.build(PROJECT,self.out)
        for filename,root in [('SHA256SUMS',c.PACKAGE),('PROJECT_SHA256SUMS',c.ROOT)]:
            path=c.PACKAGE/filename
            if path.exists():
                for line in path.read_text().splitlines():
                    expected,rel=line.split('  ',1);self.assertEqual(c.sha(root/rel),expected,rel)


if __name__=='__main__':unittest.main(verbosity=2)
