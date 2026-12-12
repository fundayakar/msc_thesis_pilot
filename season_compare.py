"""Fixed 33-date comparison on previous Adams test geometry."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import ndimage as nd
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression

O=Path('season_results'); O.mkdir(exist_ok=True)
ref=np.load('edge_ref.npz'); ids=np.load('ids.npy')
per=ref['per'].astype(bool); shared=ref['shared'].astype(bool); sections=ref['sections']
arch=pd.read_csv('boundary_audit/sections.csv').set_index('segment')
dated=pd.read_csv('boundary_audit/by_date.csv')
dates=pd.read_csv('upload/Adams_S2_2025_dates.csv').query('selected==1').date.tolist()
im=[x for n in ['P1','P2'] for x in np.load(n+'_10m.npy',mmap_mode='r')]
assert len(im)==len(dates)==33
valid=np.ones(ids.shape,bool)
for v in im: valid&=(v!=-9999).all(axis=0)
offsets=dict(NW=(0,0),NE=(0,600),SW=(600,0),SE=(600,600))
blocks={}
for k,(y,x) in offsets.items():
    sl=np.s_[y:y+600,x:x+600]
    common=nd.binary_erosion(valid[sl],structure=np.ones((13,13),bool))
    support=nd.binary_erosion(common,structure=np.ones((7,7),bool))
    blocks[k]=sl,common,support
distance=nd.distance_transform_edt(~per)

def mag_dir(a,b,c):
    m=np.sqrt(np.maximum(0,(a+c+np.hypot(a-c,2*b))/2))
    d=np.rint(np.arctan2(2*b,a-c)*2/np.pi).astype('int8')%4
    return m,d

def features(im):
    a=b=c=0; means=[]; gs=[]
    for v in im:
        u=nd.gaussian_filter(np.maximum(v,0).astype(np.float32)/10000,1,truncate=3)
        dy,dx=np.gradient(u); a=a+dx*dx;b=b+dx*dy;c=c+dy*dy
        gs.append(np.hypot(dx,dy));means.append(u)
    t=(a,b,c);m,d=mag_dir(*t)
    X=np.stack([*means,*gs,np.log1p(m*200),np.hypot(a-c,2*b)/(a+c+1e-8),
                np.log1p(nd.uniform_filter(m,5)*200)],axis=-1)
    return t,m,d,X

def ridge(m,d):
    z=np.zeros_like(m)
    for k,(dy,dx) in enumerate([(0,1),(1,1),(1,0),(1,-1)]):
        keep=(d==k)&(m>=np.roll(m,(dy,dx),(0,1)))&(m>np.roll(m,(-dy,-dx),(0,1)))
        z[keep]=m[keep]
    return z

rng=np.random.default_rng(17)
train={k:[] for k in blocks}
for held,(s0,_,_) in blocks.items():
    excluded=np.unique(ids[s0]); excluded=excluded[excluded>0]
    for source,(sl,_,support) in blocks.items():
        if source==held:continue
        f=ids[sl];d=distance[sl]
        use=(f>0)&support&~nd.binary_dilation(np.isin(f,excluded),iterations=3)
        a=np.flatnonzero(use&(d<=1)); b=np.flatnonzero(use&(d>=3))
        n=min(1300,len(a),len(b)); assert n>=300
        train[held].append((source,np.r_[rng.choice(a,n,False),rng.choice(b,n,False)],n))
sample={k:[] for k in blocks}
for k,(sl,_,_) in blocks.items():
    requests=[(h,ix,n) for h,tt in train.items() for s,ix,n in tt if s==k]
    for v in im:
        X=features(v[:,sl[0],sl[1]])[-1]
        for h,ix,n in requests:sample[h].append((X.reshape(-1,X.shape[-1])[ix],np.r_[np.ones(n),np.zeros(n)]))
models={}
for k,s in sample.items():
    X,Y=[np.concatenate(x) for x in zip(*s)]
    m=make_pipeline(StandardScaler(),LogisticRegression(C=1,max_iter=200,random_state=17)).fit(X,Y)
    coef=m[-1].coef_[0]/m[0].scale_
    models[k]=coef,m[-1].intercept_[0]-coef@m[0].mean_
    print(k,'training samples',len(Y),flush=True)
del sample

rows=[];ss=[];diag=[]
for k,(sl,common,support) in blocks.items():
    row,col=offsets[k]
    ii=arch.index[arch.block==k]
    yy,xx=sections[ii-1].transpose(1,0,2); yy-=row;xx-=col
    assert support[yy,xx].all()
    t=[]; original=[]; trained=[]
    coef,off=models[k]
    for v in im:
        tt,mag,dr,X=features(v[:,sl[0],sl[1]])
        t.append(tt);original.append(ridge(mag,dr))
        logit=np.einsum('ijk,k->ij',X,coef,dtype=np.float64)+off
        p=(1/(1+np.exp(-np.clip(logit,-30,30)))).astype(np.float32)
        trained.append(ridge(p,dr))
    mean=ridge(*mag_dir(*[sum(it[j] for it in t)/33 for j in range(3)]))
    mx=np.maximum.reduce(original); tm=np.mean(trained,axis=0); tx=np.maximum.reduce(trained)
    ci=np.flatnonzero(common)
    outlines=per[sl]&support; boundary=shared[sl]&support
    interior=(ids[sl]>0)&(distance[sl]>3)&support
    foot=((ids[sl]>0)|per[sl]|(distance[sl]<=1))&support
    def top(z,n):
        ii=np.argsort(-z.ravel()[ci],kind='stable')[:n]
        p=np.zeros(common.shape,bool); p.ravel()[ci[ii]]=True
        assert p.sum()==n and z[p].min()>0
        return p
    def dt(z,n):return nd.distance_transform_edt(~top(z,n))
    disk=np.hypot(*np.ogrid[-2:3,-2:3])<=2
    def local(z):return nd.maximum_filter(np.where(common,z,0),footprint=disk)[yy,xx]
    for budget in [.03,.05,.07]:
        n=int((common&(mean>=np.quantile(mean[common],1-budget))).sum())
        ts=[1,2,3] if budget==.05 else [2]
        cnt=[]
        for arr in [original,trained]:
            near=np.stack([dt(z,n)[yy,xx] for z in arr])
            cnt.append({tol:(near<=tol).sum(axis=2) for tol in ts})
        if budget==.05:
            expected=dated[dated.block==k].pivot(index='date',columns='segment',values='matched_at_20m').loc[dates,ii]
            assert np.array_equal(cnt[0][2],expected)
        for name,z,f,peak in [('tensor_mean',mean,0,mx),('ridge_max',mx,0,mx),('trained_mean',tm,1,tx),('trained_max',tx,1,tx)]:
            pred=top(z,n); near=nd.distance_transform_edt(~pred)
            for tol in ts:
                h=(near[yy,xx]<=tol).sum(axis=1); seen=(cnt[f][tol]>=5).sum(axis=0)
                if name=='tensor_mean' and budget==.05 and tol==2:assert np.array_equal(h/10,arch.loc[ii,'fusion_33'])
                rows.append([k,budget,tol,name,n,(boundary&(near<=tol)).sum(),boundary.sum(),
                             (pred&interior).sum(),interior.sum(),(outlines&(near<=tol)).sum(),outlines.sum(),
                             (pred&foot&(distance[sl]<=tol)).sum(),(pred&foot).sum()])
                ss.extend([k,budget,tol,name,int(s),int(u),int(v)] for s,u,v in zip(ii,h,seen))
            if budget==.05:
                ll=local(z); best=local(peak); positive=np.sort(z[common&(z>0)])
                fifth=np.sort(ll,axis=1)[:,-5]
                rank=np.searchsorted(positive,fifth,side='right')/len(positive)
                ratio=np.divide(ll,best,out=np.full_like(ll,np.nan),where=best>0)
                diag.extend([k,name,int(s),(ll[j]>0).sum(),fifth[j],rank[j],
                              np.nanmedian(ratio[j]) if np.any(best[j]>0) else np.nan,z[pred].min()] for j,s in enumerate(ii))
    print(k,'evaluation complete',flush=True)
F=pd.DataFrame(rows,columns='block budget tol method line_n shared_hit shared_n inside_edge inside_n outline_hit outline_n pred_hit pred_n'.split())
S=pd.DataFrame(ss,columns='block budget tol method segment probes_hit single_dates_ge5'.split())
D=pd.DataFrame(diag,columns='block method segment probes_any_score fifth_probe_local_score fifth_probe_candidate_percentile median_ratio_to_local_single_max score_cutoff'.split())
for df,n in [(F,'pixels_by_block'),(S,'sections'),(D,'score_diagnostic')]:df.to_csv(O/(n+'.csv'),index=False)
for _,g in F.groupby(['block','budget','tol']):assert g.line_n.nunique()==1
primary=S.query('budget==.05 and tol==2').copy()
primary['found']=primary.probes_hit>=5;primary['ever']=primary.single_dates_ge5>=1
primary['core']=primary.segment.isin(arch.index[(arch.fusion_33<.5)&(arch.dates_ge_half>=2)])
w=primary.pivot(index='segment',columns='method',values='found'); assert len(w)==122
comp=[]
for m,x in primary.groupby('method'):
    comp.append([m,x.found.sum(),(x.ever&~x.found).sum(),(x.core&x.found).sum(),
                 (w[m]&~w.tensor_mean).sum(),(~w[m]&w.tensor_mean).sum()])
pd.DataFrame(comp,columns='method found missed_with_single_hit core_found gained_vs_tensor lost_vs_tensor'.split()).to_csv(O/'primary_sections_summary.csv',index=False)
print(F.query('budget==.05 and tol==2').groupby('method')[['shared_hit','shared_n','inside_edge']].sum())
print(comp)
