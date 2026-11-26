import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from sklearn.metrics import roc_curve, precision_recall_curve
from sklearn.calibration import calibration_curve
from config import PROCESSED, RAW, TABLES, FIGURES

NAVY, TEAL, CORAL, GRAY = '#172C46', '#008C95', '#D66B58', '#8795A5'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':NAVY,'text.color':NAVY,'axes.titleweight':'bold','axes.grid':True,'grid.alpha':.15,'figure.facecolor':'white','axes.axisbelow':True})


def save(fig, name):
    fig.savefig(os.path.join(FIGURES,name+'.png'),dpi=220,bbox_inches='tight',facecolor=fig.get_facecolor())
    fig.savefig(os.path.join(FIGURES,name+'.svg'),bbox_inches='tight')
    plt.close(fig)


def km(times, events):
    x,y = [0],[1.0]; survival = 1.0
    for time in np.sort(np.unique(times[events==1])):
        survival *= 1-((times==time)&(events==1)).sum()/(times>=time).sum()
        x.append(time); y.append(survival)
    x.append(times.max()); y.append(survival)
    return x,y


def plot_workflow():
    fig, ax = plt.subplots(figsize=(12,3.3)); fig.patch.set_facecolor(NAVY); ax.set_xlim(0,12); ax.set_ylim(0,3.3); ax.axis('off')
    ax.text(.3,2.95,'ONCOTRACE',color='white',fontsize=22,weight='bold'); ax.text(.3,2.55,'From longitudinal molecular signals to clinical outcomes',color='#A7DDE0',fontsize=11)
    stages = [('01','SIMULATE','Clinical + genomic\nMolecular + imaging'),('02','INTEGRATE','Patient-level cohort\nTemporal features'),('03','ANALYZE','Molecular kinetics\nLandmark survival'),('04','PREDICT','Held-out evaluation\nIncremental value')]
    for i,(number,title,subtitle) in enumerate(stages):
        x=.3+i*3; ax.add_patch(FancyBboxPatch((x,.45),2.4,1.65,boxstyle='round,pad=.08',facecolor='#233F5C',edgecolor='#497087')); ax.text(x+.17,1.76,number,color='#63D5CE',weight='bold'); ax.text(x+.17,1.36,title,color='white',weight='bold',fontsize=12); ax.text(x+.17,.78,subtitle,color='#D8E7EF',fontsize=9)
        if i<3: ax.annotate('',xy=(x+2.92,1.25),xytext=(x+2.51,1.25),arrowprops=dict(arrowstyle='->',color='#63D5CE',lw=2))
    save(fig,'workflow')


def plot_results():
    cohort = pd.read_csv(os.path.join(PROCESSED,'cohort.csv')); molecular = pd.read_csv(os.path.join(RAW,'molecular.csv'))
    fig, ax = plt.subplots(figsize=(10,4.4)); measured = cohort.dropna(subset=['tumor_change_w12']).sort_values('tumor_change_w12'); ax.bar(np.arange(len(measured)),measured.tumor_change_w12,color=np.where(measured.response_w12==1,TEAL,CORAL),width=1); ax.axhline(-30,color=NAVY,ls='--',lw=1); ax.set(title='Radiographic response | Week 12',xlabel='Patients with available imaging, ordered by change',ylabel='Tumor change (%)'); ax.set_xticks([]); save(fig,'waterfall')
    fig, ax = plt.subplots(figsize=(7,4.5)); longitudinal = molecular.merge(cohort[['patient_id','response_w12','ctdna_vaf_w0']],on='patient_id'); longitudinal['log_ratio']=np.log2(longitudinal.ctdna_vaf/longitudinal.ctdna_vaf_w0)
    for response,color,label in [(0,CORAL,'Nonresponse'),(1,TEAL,'Response')]:
        stats=longitudinal[longitudinal.response_w12==response].groupby('week').log_ratio.agg(['median',lambda x:x.quantile(.25),lambda x:x.quantile(.75)]); ax.plot(stats.index,stats['median'],marker='o',color=color,label=label); ax.fill_between(stats.index.to_numpy(),stats.iloc[:,1].to_numpy(),stats.iloc[:,2].to_numpy(),color=color,alpha=.17)
    ax.axhline(-1,color=GRAY,ls='--'); ax.set(title='Molecular trajectories by week 12 outcome',xlabel='Study week',ylabel='log₂(ctDNA / baseline)',xticks=[0,3,6,12]); ax.legend(frameon=False); save(fig,'molecular_kinetics')
    fig, ax=plt.subplots(figsize=(7,4.5)); landmark=cohort[(cohort.pfs_days>21)&cohort.molecular_response_w3.notna()]
    for response,color,label in [(0,CORAL,'<50% reduction'),(1,TEAL,'≥50% reduction')]:
        group=landmark[landmark.molecular_response_w3==response]; x,y=km(group.pfs_days.to_numpy()-21,group.pfs_event.to_numpy()); ax.step(x,y,where='post',color=color,lw=2,label=f'{label} (n={len(group)})')
    ax.set(title='Progression-free survival | Week 3 landmark',xlabel='Days after landmark',ylabel='Progression-free probability',ylim=(0,1.03)); ax.legend(frameon=False); save(fig,'landmark_survival')
    predictions=pd.read_csv(os.path.join(TABLES,'heldout_predictions.csv')); metrics=pd.read_csv(os.path.join(TABLES,'model_metrics.csv')); fig, axes=plt.subplots(1,3,figsize=(12,4))
    for name,color in [('Baseline',GRAY),('Baseline + molecular',TEAL)]:
        actual=predictions.response_w12; probability=predictions[name]; fpr,tpr,_=roc_curve(actual,probability); precision,recall,_=precision_recall_curve(actual,probability); observed,expected=calibration_curve(actual,probability,n_bins=5,strategy='quantile'); auc=metrics.loc[metrics.model==name,'roc_auc'].iloc[0]; axes[0].plot(fpr,tpr,color=color,lw=2,label=f'{name} ({auc:.2f})'); axes[1].plot(recall,precision,color=color,lw=2); axes[2].plot(expected,observed,color=color,marker='o')
    axes[0].plot([0,1],[0,1],ls='--',color=GRAY); axes[1].axhline(actual.mean(),ls='--',color=GRAY); axes[2].plot([0,1],[0,1],ls='--',color=GRAY); axes[0].set(title='ROC',xlabel='False positive rate',ylabel='True positive rate'); axes[1].set(title='Precision–recall',xlabel='Recall',ylabel='Precision'); axes[2].set(title='Calibration',xlabel='Predicted probability',ylabel='Observed fraction'); axes[0].legend(frameon=False,fontsize=8); fig.suptitle('Does early molecular profiling add predictive value?',weight='bold',x=.08,ha='left'); fig.tight_layout(); save(fig,'model_evaluation')
    fig,ax=plt.subplots(figsize=(9,4)); subset=cohort.dropna(subset=['ctdna_vaf_log2_change_w3','tumor_change_w12']); ax.scatter(subset.ctdna_vaf_log2_change_w3,subset.tumor_change_w12,c=np.where(subset.response_w12==1,TEAL,CORAL),alpha=.65,s=25,edgecolors='none'); ax.axvline(-1,ls='--',color=GRAY); ax.axhline(-30,ls='--',color=GRAY); ax.set(title='Early molecular change versus later imaging',xlabel='Week 3 log₂(ctDNA / baseline)',ylabel='Week 12 tumor change (%)'); save(fig,'molecular_radiographic')
    plot_workflow()

if __name__ == '__main__': plot_results()
