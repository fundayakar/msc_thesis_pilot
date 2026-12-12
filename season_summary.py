"""Aggregate the pre-defined primary comparison and paired section checks."""
import numpy as np
import pandas as pd
from pathlib import Path
o=Path('season_results')
f=pd.read_csv(o/'pixels_by_block.csv')
keys=['budget','tol','method']
p=f.drop(columns='block').groupby(keys).sum().reset_index()
a=p.pred_hit/p.pred_n;b=p.outline_hit/p.outline_n
p['outline_f1']=2*a*b/(a+b)
p['shared_recall']=p.shared_hit/p.shared_n
p['interior_pct']=100*p.inside_edge/p.inside_n
p.to_csv(o/'pooled.csv',index=False)
s=pd.read_csv(o/'sections.csv').query('budget==.05 and tol==2')
w=s.pivot(index='segment',columns='method',values='probes_hit').ge(5)
w=w.join(pd.read_csv('boundary_audit/sections.csv').set_index('segment')[['pair','block']])
rng=np.random.default_rng(17)
result=[]
for method in ('ridge_max','trained_mean','trained_max'):
    x=w[method].astype(int)-w.tensor_mean.astype(int)
    g=x.groupby(w.pair).agg(['sum','size']).to_numpy()
    d=g[rng.integers(0,len(g),size=(10000,len(g)))].sum(axis=1)
    a,b=np.percentile(d[:,0]/d[:,1],[2.5,97.5])
    result.append([method,(x>0).sum(),(x<0).sum(),x.mean(),a,b])
pd.DataFrame(result,columns=['method','gained','lost','diff','lo','hi']).to_csv(o/'paired_section_difference.csv',index=False)
z=s.merge(pd.read_csv(o/'score_diagnostic.csv'),on=['block','method','segment'])
z=z[(z.probes_hit<5)&(z.single_dates_ge5>0)].copy()
z['five_local_candidates']=z.probes_any_score>=5
print(z.groupby('method').agg(n=('segment','size'),at_least_five=('five_local_candidates','sum'),
    rank=('fifth_probe_candidate_percentile','median'),ratio=('median_ratio_to_local_single_max','median')))
print(pd.DataFrame(result))
