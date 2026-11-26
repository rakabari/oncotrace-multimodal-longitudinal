import os
import pandas as pd
from config import PROCESSED, TABLES


def summarize():
    cohort = pd.read_csv(os.path.join(PROCESSED,'cohort.csv'))
    summary = cohort.groupby('treatment_arm').agg(patients=('patient_id','size'),median_age=('age','median'),response_evaluable=('response_w12','count'),response_rate=('response_w12','mean'),molecular_evaluable=('molecular_response_w3','count'),molecular_response_rate=('molecular_response_w3','mean'),pfs_events=('pfs_event','sum'),grade_3plus_rate=('adverse_event_grade',lambda grades: (grades>=3).mean()))
    summary.to_csv(os.path.join(TABLES,'arm_summary.csv'))
    cohort.isna().sum().rename('missing').to_csv(os.path.join(TABLES,'missingness.csv'))

if __name__ == '__main__': summarize()
