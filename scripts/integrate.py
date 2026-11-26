import os
import numpy as np
import pandas as pd
from config import RAW, PROCESSED


def build_cohort():
    clinical, genomics, molecular, imaging = [pd.read_csv(os.path.join(RAW,name+'.csv')) for name in ('clinical','genomics','molecular','imaging')]
    cohort = clinical.merge(genomics,on='patient_id',validate='one_to_one')
    for frame, variables in [(molecular,['ctdna_vaf','il6_pg_ml','ifng_pg_ml']),(imaging,['tumor_mm'])]:
        wide = frame.pivot(index='patient_id',columns='week',values=variables)
        wide.columns = [f'{variable}_w{week}' for variable,week in wide.columns]
        cohort = cohort.merge(wide,on='patient_id',how='left',validate='one_to_one')
    for variable in ('ctdna_vaf','il6_pg_ml','ifng_pg_ml'):
        cohort[f'{variable}_log2_change_w3'] = np.log2(cohort[f'{variable}_w3']/cohort[f'{variable}_w0'])
    cohort['tumor_change_w12'] = 100*(cohort.tumor_mm_w12/cohort.tumor_mm_w0-1)
    cohort['response_w12'] = np.where(cohort.tumor_change_w12.notna(),(cohort.tumor_change_w12<=-30).astype(float),np.nan)
    cohort.loc[(cohort.pfs_event==1)&(cohort.pfs_days<=84),'response_w12'] = 0
    cohort['molecular_response_w3'] = np.where(cohort.ctdna_vaf_w3.notna(),(cohort.ctdna_vaf_w3/cohort.ctdna_vaf_w0<=.5).astype(float),np.nan)
    cohort['ctdna_clearance_w3'] = np.where(cohort.ctdna_vaf_w3.notna(),(cohort.ctdna_vaf_w3<.001).astype(float),np.nan)
    cohort.to_csv(os.path.join(PROCESSED,'cohort.csv'),index=False)
    return cohort

if __name__ == '__main__': build_cohort()
