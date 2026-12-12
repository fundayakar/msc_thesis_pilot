"""Image-only, multispectral raster edge extraction. Scores are computed only afterwards."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy import ndimage as nd
out=Path('edges_out');out.mkdir(exist_ok=True)
dates=pd.read_csv('upload/Adams_S2_2025_dates.csv').query('selected==1').date.str[5:].tolist()
p0=pd.read_csv('prior/all_anchors.csv').query('q==0.95 and first_best')
p0k=pd.read_csv('prior/spatial_cv.csv').query('quantile==0.95')
audit=pd.read_csv('prior/segment_audit.csv');included=audit.included.to_numpy()
r=np.load('edge_ref.npz');ids=np.load('ids.npy')
arr=[np.load(p+'_10m.npy',mmap_mode='r') for p in ['P1','P2']]
full=[x for p in arr for x in p]
valid=np.ones((1200,1200),bool)
for v in full:valid&=(v!=-9999).all(axis=0)
summary=[];sl=[];choice=[];packs={}
def nms(A,B,C):
    mag=np.sqrt(np.maximum(0,(A+C+np.hypot(A-C,2*B))/2))
    direction=(np.rint(np.arctan2(2*B,A-C)*2/np.pi).astype('int8')%4)
    ridge=np.zeros(mag.shape,np.float32)
    for k,(dy,dx) in enumerate([(0,1),(1,1),(1,0),(1,-1)]):
        test=(direction==k)&(mag>=np.roll(mag,(dy,dx),(0,1)))&(mag>np.roll(mag,(-dy,-dx),(0,1)))
        ridge[test]=mag[test]
    return ridge
def at_budget(ridge,valid,b):
    threshold=np.quantile(ridge[valid],1-b)
    assert threshold>0
    return valid&(ridge>=threshold)
def counts(tol,pred,ref,sh,domain,support,dist):
    dp=nd.distance_transform_edt(~pred); gt=ref&support
    interior=support&(domain)&(dist>3); segs=sh&support
    pred_eval=pred&domain&support
    return dict(pred_n=pred_eval.sum(),pred_hit=(pred_eval&(dist<=tol)).sum(),
                ref_n=gt.sum(),ref_hit=(gt&(dp<=tol)).sum(),shared_n=segs.sum(),
                shared_hit=(segs&(dp<=tol)).sum(),interior_n=interior.sum(),interior_edge=(interior&pred).sum())
def calc(df):
    pr=df.pred_hit/df.pred_n;re=df.ref_hit/df.ref_n
    return df.assign(precision=pr,recall=re,f1=2*pr*re/(pr+re),shared_recall=df.shared_hit/df.shared_n,
                     interior_pct=100*df.interior_edge/df.interior_n)
for block,(row,col) in {'NW':(0,0),'NE':(0,600),'SW':(600,0),'SE':(600,600)}.items():
    s=np.s_[row:row+600,col:col+600]
    v=valid[s]; common=nd.binary_erosion(v,structure=np.ones((13,13),bool))
    support=nd.binary_erosion(common,structure=np.ones((7,7),bool))
    dom=(ids[s]>0);ref=r['per'][s].astype(bool);sh=r['shared'][s].astype(bool)
    dist=nd.distance_transform_edt(~ref);domain=(dom|ref|(dist<=1))
    mats=[];masks=[];links=[];diffs=[];ridges=[]
    def strength(v):
        # spectral units: harmonized SR/10000. All images, blocks and bands use the same scale.
        xx=xy=yy=0
        for band in v:
            smooth=nd.gaussian_filter(np.maximum(band,0).astype(np.float32)/10000,1,truncate=3)
            dy,dx=np.gradient(smooth);xx=xx+dx*dx;xy=xy+dx*dy;yy=yy+dy*dy
        return (xx,xy,yy)
    anchor=p0[(p0.block==block)&(p0.method=='one')].iloc[0]['first'];first=dates.index(anchor)
    for idx,image in enumerate(full):
        z=image[:,s[0],s[1]]
        mat=strength(z); mats.append(mat)
        ridge=nms(*mat);ridges.append(ridge);mask=at_budget(ridge,common,.05);masks.append(mask)
        lab,n=nd.label(mask,structure=np.ones((3,3),bool));sz=np.bincount(lab.ravel());sz[0]=0;links.append(sz[lab]>=10)
        f=full[first][:,s[0],s[1]];diffs.append(np.abs(z[:,common].astype(np.int32)-f[:,common]).mean())
    opts=[j for j in range(len(dates)) if j!=first]
    old=nd.distance_transform_edt(~masks[first])<=2
    blind=max(opts,key=lambda j:links[j].sum());aware=max(opts,key=lambda j:(links[j]&~old).sum())
    change=max(opts,key=lambda j:diffs[j])
    group={'single':[first],'spectral_blind':[first,dates.index(p0[(p0.block==block)&(p0.method=='blind')].iloc[0].second)],
           'spectral_aware':[first,dates.index(p0[(p0.block==block)&(p0.method=='aware')].iloc[0].second)],
           'edge_blind':[first,blind],'edge_aware':[first,aware],'max_change':[first,change],
           'all_dates':list(range(len(dates)))}
    for k in [2,3,4,5]:
        group['budget_'+str(k)]=[dates.index(d) for d in p0k[(p0k.test_block==block)&(p0k.k==k)].iloc[0].dates_MM_DD.split('|')]
    # Candidate alone, as a diagnostic for the fixed-first comparison.
    for key in ['spectral_aware','edge_aware','edge_blind']:group[key+'_alone']=[group[key][-1]]
    for method,idx in group.items():
        choice.append([block,method,'|'.join(dates[j] for j in idx)])
        tensor=[sum(mats[j][k] for j in idx)/len(idx) for k in range(3)]
        ridge=nms(*tensor)
        for budget in [.03,.05,.07]:
            pred=at_budget(ridge,common,budget)
            for tol in ([1,2,3] if budget==.05 else [2]):
                c=counts(tol,pred,ref,sh,domain,support,dist)
                summary.append(dict(block=block,method=method,budget=budget,tol=tol,**c))
            if budget==.05:
                # Keep a strong edge seen on either individual date. Same 5% budget.
                # Unlike tensor averaging, this does not suppress a one-date ridge before ranking.
                if method in ['single','spectral_aware','edge_blind','edge_aware','max_change']:
                    peak=at_budget(np.maximum.reduce([ridges[j] for j in idx]),common,budget)
                    c=counts(2,peak,ref,sh,domain,support,dist)
                    summary.append(dict(block=block,method=method+'_peak',budget=budget,tol=2,**c))
                if method in ['single','spectral_aware','edge_aware','budget_2','all_dates']:
                    if method not in packs:packs[method]=np.zeros(valid.shape,np.uint8)
                    packs[method][s]=np.where(support,pred,255)
                dp=nd.distance_transform_edt(~pred)
                for n in np.where(included&(audit.block.to_numpy()==block))[0]:
                    ys,xs=r['sections'][n].copy();ys-=row;xs-=col
                    if not ((xs>=0)&(xs<600)&(ys>=0)&(ys<600)).all() or not support[ys,xs].all():continue
                    sl.append([block,method,n+1,audit.group.iloc[n],(dp[ys,xs]<=2).mean()])
    print(block,anchor,dates[blind],dates[aware],int(support.sum()),flush=True)
    del mats
df=pd.DataFrame(summary);calc(df).to_csv(out/'fold_metrics.csv',index=False)
pooled=calc(df.drop(columns='block').groupby(['budget','tol','method']).sum().reset_index());pooled.to_csv(out/'pooled.csv',index=False)
pd.DataFrame(choice,columns=['block','method','dates_MM_DD']).to_csv(out/'dates.csv',index=False)
pd.DataFrame(sl,columns=['block','method','segment','crop_group','fraction_within20m']).to_csv(out/'segment_recall.csv',index=False)
np.savez_compressed('predictions_edges.npz',**packs)
print(pooled.query('budget==.05 and tol==2')[['method','precision','recall','f1','shared_recall','interior_pct']].to_string(index=False))
