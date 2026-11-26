import os
import sys
import unittest
import pandas as pd

sys.path.insert(0,os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'scripts'))
from config import RAW, PROCESSED, TABLES, N_PATIENTS
from model import BASELINE, MOLECULAR


class TestCohort(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.cohort = pd.read_csv(os.path.join(PROCESSED,'cohort.csv'))

    def test_patient_keys(self):
        self.assertEqual(len(self.cohort),N_PATIENTS)
        self.assertTrue(self.cohort.patient_id.is_unique)
        for name in ('molecular','imaging'):
            frame = pd.read_csv(os.path.join(RAW,name+'.csv'))
            self.assertFalse(frame.duplicated(['patient_id','week']).any())
            self.assertTrue(frame.patient_id.isin(self.cohort.patient_id).all())

    def test_response(self):
        progressed = self.cohort[(self.cohort.pfs_event==1)&(self.cohort.pfs_days<=84)]
        self.assertTrue((progressed.response_w12==0).all())

    def test_landmark(self):
        predictions = pd.read_csv(os.path.join(TABLES,'heldout_predictions.csv'))
        linked = predictions.merge(self.cohort,on='patient_id',validate='one_to_one')
        self.assertTrue((linked.pfs_days>21).all())
        self.assertTrue(linked.response_w12_y.notna().all())
        self.assertFalse(any('_w6' in f or '_w12' in f or 'pfs' in f for f in BASELINE+MOLECULAR))

    def test_vaf(self):
        molecular = pd.read_csv(os.path.join(RAW,'molecular.csv'))
        self.assertTrue(molecular.ctdna_vaf.between(0,1).all())

if __name__ == '__main__': unittest.main()
