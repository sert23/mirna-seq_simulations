from pathlib import Path
import pandas as pd
root=Path('.')
files=sorted((root/'DE_results').rglob('AUC.tsv'))
assert len(files)==9000 and all((p.parent/'COMPLETE').exists() for p in files),len(files)
data=pd.concat([pd.read_csv(p,sep='\t') for p in files],ignore_index=True)
assert len(data)==63000
for c in ['AUC','recall','precision','false_positive_rate']:
 data[c+'_undefined_reason']=''
data.loc[data.n_positive==0,'AUC_undefined_reason']='no eligible positives'
data.loc[data.n_null==0,'AUC_undefined_reason']='no eligible nulls'
data.loc[data.n_positive==0,'recall_undefined_reason']='no eligible positives'
data.loc[data.n_calls==0,'precision_undefined_reason']='no calls'
data.loc[data.n_null==0,'false_positive_rate_undefined_reason']='no eligible nulls'
data.to_csv(root/'scores_all.tsv',sep='\t',index=False)
keys=['tissue','n_affected','n_up','n_down','share_pct','comparison','Method']
metrics=['AUC','recall','precision','false_positive_rate']
summary=data.groupby(keys,dropna=False)[metrics].agg(['mean','std','count'])
summary.columns=['_'.join(c) for c in summary.columns]
summary.reset_index().to_csv(root/'scores_summary.tsv',sep='\t',index=False)
piv=data.pivot(index=['tissue','n_affected','n_up','n_down','comparison','Method','replicate'],columns='share_pct',values='AUC')
for high,low in [(40,10),(70,10),(70,40)]:
 piv[f'difference_{high}_minus_{low}']=piv[high]-piv[low]
piv.reset_index().to_csv(root/'paired_concentration_auc_differences.tsv',sep='\t',index=False)
print('Verified',len(files),'comparisons and',len(data),'scores')
