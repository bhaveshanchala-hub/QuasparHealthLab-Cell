"""Run from the QHL repository root with Python 3.12 and NumPy.
    python -I /path/to/check_pilot.py
Only synthetic cases in fresh temporary directories are read or written.
"""
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path.cwd()
FX = ROOT / 'examples/vaccine-cases/four-candidate-check/authentic'
if not (FX / 'candidates.csv').exists():
    raise SystemExit('Run from the QuasparHealthLab-Cell checkout with the authentic synthetic fixtures.')
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / 'src'))
import vaccine_case as vc


def fixture(name):
    return (FX / name).read_text(encoding='utf-8')


HIT = fixture('outcomes-hit.csv')
MISS = fixture('outcomes-complete.csv')
PAIR = json.loads(fixture('paired-before-freeze.json'))


class PilotChecks(unittest.TestCase):
    def case(self, mode='blinded'):
        td = tempfile.TemporaryDirectory()
        self.addCleanup(td.cleanup)
        self.store = vc.VaccineCaseStore(td.name)
        c = self.store.create('Review', 'AUDIT1', specimen='S1', synthetic=True, study_mode=mode)
        c.import_csv('candidates', fixture('candidates.csv'))
        return c

    def score(self, c, outcomes=HIT):
        c.record_ranking(list('ABCD'))
        c.freeze_ranking()
        c.import_csv('outcomes', outcomes)
        return self.store.open(c.case_id).export_record()

    def call_d(self, c):
        return next(row['induced_after']['call'] for row in c.view()['matrix']['candidates']
                    if row['candidate_id'] == 'D')

    def check_rejection(self, bad):
        c = self.case()
        ref = self.score(c)
        self.assertEqual(ref['recorded_vs_measured']['your_result'], 'hit')
        before = c.input_versions('outcomes.json')
        state = c.outcomes_path().read_bytes()
        with self.assertRaises(vc.CaseError):
            if isinstance(bad, str):
                c.import_csv('outcomes', bad, reason='Synthetic correction test')
            else:
                c.import_outcomes(bad, reason='Synthetic correction test')
        reopened = self.store.open(c.case_id)
        self.assertEqual(before, reopened.input_versions('outcomes.json'))
        self.assertEqual(state, reopened.outcomes_path().read_bytes())
        self.assertEqual(ref, reopened.export_record())

    def test_reject_mixed_unknown_id(self):
        self.check_rejection(fixture('outcomes-unknown-id.csv'))

    def test_reject_conflicting_calls(self):
        self.check_rejection(fixture('outcomes-conflict.csv'))

    def test_reject_duplicate_responder_columns(self):
        self.check_rejection('candidate_id,responder,responder\nA,yes,no\nB,no,no\nC,no,no\nD,yes,yes\n')

    def test_reject_unrecognized_nonblank_call(self):
        self.check_rejection(HIT.replace('A,AUDIT1,S1,yes', 'A,AUDIT1,S1,yees'))

    def test_reject_missing_column(self):
        self.check_rejection('candidate_id,patient,specimen\nA,AUDIT1,S1\n')

    def test_reject_missing_id(self):
        self.check_rejection(MISS + ',AUDIT1,S1,yes,Synthetic,SYNTHETIC\n')

    def test_reject_empty_json_table(self):
        self.check_rejection({'records': []})

    def test_reject_malformed_json_call(self):
        self.check_rejection({'records': [{'candidate_id': 'A', 'responder': 'yees'}]})

    def test_valid_partial_preserves_positions(self):
        x = self.score(self.case(), fixture('outcomes-partial.csv'))['recorded_vs_measured']
        self.assertEqual(x['your_result'], 'indeterminate')
        self.assertEqual(x['methods'][0]['top'], list('ABC'))
        self.assertEqual(x['your_rank_of_first_responder'], 4)
        self.assertEqual(x['unmeasured_denominator'], 1)

    def test_valid_correction_needs_reason_and_is_versioned_once(self):
        c = self.case()
        self.score(c)
        with self.assertRaises(vc.CaseError):
            c.import_csv('outcomes', MISS)
        c.import_csv('outcomes', MISS, reason='Synthetic correction')
        c.import_csv('outcomes', MISS)
        audit = c.input_versions('outcomes.json')
        self.assertEqual(audit['version'], 2)
        self.assertEqual(audit['audit'][-1]['reason'], 'Synthetic correction')
        self.assertEqual(c.compare_recorded_vs_measured()['your_result'], 'miss')

    def test_fresh_blinded_stays_protected(self):
        c = self.case()
        c.import_json('prepost', PAIR)
        self.assertIsNone(self.call_d(c))
        r = self.score(c)
        self.assertTrue(r['blinding_verifiable'])
        self.assertFalse(r['outcome_exposed_before_freeze'])

    def test_exposed_report_matches_warning(self):
        c = self.case(None)
        c.import_json('prepost', PAIR)
        self.assertEqual(self.call_d(c), 'positive')
        c = self.store.open(c.case_id)
        c.set_study_mode('blinded')
        report = self.score(c)
        self.assertFalse(report['blinding_verifiable'])
        self.assertTrue(report['outcome_exposed_before_freeze'])
        cmp = report['recorded_vs_measured']
        self.assertFalse(cmp['blinding_verifiable'])
        self.assertNotIn('outcomes were hidden until', cmp['study_mode_note'].lower())
        self.assertFalse(cmp['interpretation'].lower().startswith('blinded single-case'))
        self.assertNotIn('before any outcome was imported', report['recorded_ranking']['integrity'].lower())

    def test_mode_switch_exposure_survives_reopen(self):
        c = self.case()
        c.import_json('prepost', PAIR)
        self.assertIsNone(self.call_d(c))
        c.set_study_mode('retrospective')
        self.assertEqual(self.call_d(c), 'positive')
        c = self.store.open(c.case_id)
        c.set_study_mode('blinded')
        r = self.score(c)
        self.assertFalse(r['blinding_verifiable'])
        self.assertTrue(r['outcome_exposed_before_freeze'])
        self.assertFalse(r['recorded_ranking']['blinding_verifiable'])

    def test_retrospective_has_no_verified_blinding(self):
        self.assertFalse(self.score(self.case('retrospective'))['blinding_verifiable'])

    def test_legacy_history_missing_cannot_prove_blinding(self):
        c = self.case(None)
        c.import_json('prepost', PAIR)
        self.assertEqual(self.call_d(c), 'positive')
        # Only the temporary synthetic case is changed. Emulate a legacy header
        # with no evidence of how the endpoint had been managed.
        meta = c.dir / 'meta.json'
        old_keys = ('format','case_id','patient','title','description','tumour_type',
                    'specimen','specimen_type','collection_time','origin','synthetic',
                    'source','specimen_relationships','study_mode','created')
        m = json.loads(meta.read_text(encoding='utf-8'))
        meta.write_text(json.dumps({k: m[k] for k in old_keys if k in m}),encoding='utf-8')
        c = self.store.open(c.case_id)
        self.assertEqual(self.call_d(c), 'positive')
        c.set_study_mode('blinded')
        self.assertFalse(self.score(c)['blinding_verifiable'])


if __name__ == '__main__':
    unittest.main(verbosity=2)
