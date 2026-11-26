import os
import numpy as np
import pandas as pd
from config import RAW, SEED, N_PATIENTS


def simulate():
    rng = np.random.default_rng(SEED)
    n = N_PATIENTS
    patient_ids = [f'OT-{i:04d}' for i in range(1, n + 1)]
    treatment = rng.integers(0, 2, n)
    pdl1 = rng.beta(1.3, 2, n) * 100
    tmb = rng.lognormal(2.1, .65, n)
    stk11 = rng.binomial(1, .19, n)
    keap1 = rng.binomial(1, .15, n)
    ecog = rng.choice([0, 1, 2], n, p=[.35, .55, .10])
    latent_response = .45*treatment + .018*(pdl1-35) + .045*(tmb-8) - .65*stk11 - .55*keap1 - .25*ecog + rng.normal(0, 1, n)
    baseline_vaf = rng.lognormal(-3.4, .85, n).clip(.001, .45)
    baseline_tumor = rng.lognormal(4.3, .35, n)
    event_time = rng.exponential(260*np.exp(.45*latent_response))
    followup = rng.uniform(180, 650, n)
    clinical = pd.DataFrame(dict(patient_id=patient_ids, age=rng.integers(42, 85, n), sex=rng.choice(['Female','Male'], n), smoking_history=rng.choice(['Never','Former','Current'], n, p=[.15,.65,.20]), ecog=ecog, treatment_arm=np.where(treatment, 'IO + chemotherapy', 'IO monotherapy'), pfs_days=np.minimum(event_time, followup).round(2), pfs_event=(event_time<=followup).astype(int), adverse_event_grade=np.clip(rng.poisson(1.1+.65*treatment),0,4), discontinuation=rng.binomial(1,.10+.08*treatment)))
    genomic = pd.DataFrame(dict(patient_id=patient_ids, pdl1_percent=pdl1.round(2), tmb_mut_per_mb=tmb.round(2), KRAS=rng.binomial(1,.30,n), STK11=stk11, KEAP1=keap1, TP53=rng.binomial(1,.48,n)))
    molecular, imaging = [], []
    baseline_il6 = rng.lognormal(1.9,.55,n); baseline_ifng = rng.lognormal(2.1,.5,n)
    for week in (0,3,6,12):
        vaf = baseline_vaf if week == 0 else baseline_vaf*np.exp(-week/6*latent_response + rng.normal(0,.38,n))
        il6 = baseline_il6 if week == 0 else baseline_il6*np.exp(-week/18*latent_response+rng.normal(0,.2,n))
        ifng = baseline_ifng if week == 0 else baseline_ifng*np.exp(week/18*latent_response+rng.normal(0,.2,n))
        observed = np.ones(n,dtype=bool) if week == 0 else (event_time>week*7)&(rng.random(n)>.04)
        for i in np.flatnonzero(observed): molecular.append((patient_ids[i],week, min(vaf[i],.95),il6[i],ifng[i]))
        if week in (0,6,12):
            tumor = baseline_tumor if week == 0 else baseline_tumor*np.exp(-week/12*(.30+.40*latent_response)+rng.normal(0,.16,n))
            for i in np.flatnonzero(observed): imaging.append((patient_ids[i],week,tumor[i]))
    for name, frame in [('clinical',clinical),('genomics',genomic),('molecular',pd.DataFrame(molecular,columns=['patient_id','week','ctdna_vaf','il6_pg_ml','ifng_pg_ml'])),('imaging',pd.DataFrame(imaging,columns=['patient_id','week','tumor_mm']))]: frame.to_csv(os.path.join(RAW,name+'.csv'),index=False)

if __name__ == '__main__': simulate()
