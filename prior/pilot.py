import numpy as np,pandas as pd,itertools as it,os
from pathlib import Path
out=Path('Adams_Pilot');out.mkdir(exist_ok=True)
rows=pd.read_csv('upload/Adams_S2_2025_dates.csv').query('selected==1')
dates=rows.date.to_numpy();short=[d[5:] for d in dates];D=len(dates)
cube=np.concatenate([np.load(p+'_10m.npy',mmap_mode='r') for p in ['P1','P2']]).reshape(D,4,-1)
assert np.allclose((cube[:,0]!=-9999).mean(1),rows.clear_fraction)
common=(cube!=-9999).all((0,1))
print('Common area fraction',common.mean())
z=np.load('samples.npz');loc=z['loc'];pix=z['pix']
pairs=pd.read_csv('pairs.csv')
meta=pd.DataFrame(loc,columns=['pair','x','y','x0','y0','x1','y1'])
meta['pair']=meta.pair.astype(int);meta=meta.join(pairs.set_index('pair'),on='pair')
meta['segment']=np.arange(len(meta))+1
meta['group']=np.where(meta.crop_a==meta.crop_b,'Same','Different')
meta['block']=np.where(meta.y>=5186000,'N','S').astype(object)+np.where(meta.x>=344000,'E','W')
scores=[];ct=[];masks=[]
for probes in pix:
    lines=[];counts=[]
    for offset in probes:
        sides=[]
        for side in offset.reshape(2,-1):
            idx=np.unique(side[(side>=0)&common[side]])
            sides.append(idx)
        counts.append(min(map(len,sides)))
        if counts[-1]<12 or np.intersect1d(*sides).size:
            lines.append(np.full(D,np.nan));continue
        a,b=[cube[:,:,ix].astype(float)/10000 for ix in sides]
        delta=a.mean(-1)-b.mean(-1)
        var=(a.var(-1,ddof=1)+b.var(-1,ddof=1))/2
        lines.append(np.sqrt(np.mean(delta**2/(var+0.005**2),axis=1)))
    scores.append(lines);ct.append(counts)
ct=np.array(ct);scores=np.array(scores)
ok=np.isfinite(scores[:,:,0]);sel=ok[:,0]&ok[:,1:].any(1)
ctrl=1+np.argmax(np.where(ok[:,1:],ct[:,1:],-1),axis=1)
meta['min_side_pixels']=ct[:,0];meta['ctrl_min_side_pixels']=ct[np.arange(len(ct)),ctrl]
meta['control_index']=ctrl;meta['included']=sel
meta.to_csv(out/'segment_audit.csv',index=False)
A=scores[sel,0];B=scores[np.where(sel)[0],ctrl[sel]]
m=meta[sel].reset_index(drop=True);n=len(m)
print('n',n,'pairs',m.pair.nunique(),'eligible real',ok[:,0].sum(),pd.crosstab(m.block,m.group))
def write_score(s,f):
    pd.concat([m[['segment','pair','crop_a','crop_b','group','block']],pd.DataFrame(s,columns=dates)],axis=1).to_csv(out/f,index=False,float_format='%.6f')
write_score(A,'reference_contrast.csv');write_score(B,'control_contrast.csv')
folds={}
for region in sorted(m.block.unique()):
    test=(m.block==region).to_numpy()
    ids=np.unique(m.loc[test,['fid_a','fid_b']])
    train=~(test|m.fid_a.isin(ids).to_numpy()|m.fid_b.isin(ids).to_numpy())
    folds[region]=(train,test)
    print(region,train.sum(),test.sum(),np.quantile(B[train],.95))
def bits(v):return [int.from_bytes(np.packbits(col).tobytes(),'little') for col in v.T]
def combos(R,C,ks,admit=None):
    binary,bctrl=bits(R),bits(C)
    for k in ks:
        best=-999;res=None
        for ids in it.combinations(range(D) if admit is None else admit,k):
            x=y=0
            for j in ids:x|=binary[j];y|=bctrl[j]
            r=x.bit_count();c=y.bit_count()
            key=(r-c,r)
            if res is None or key>best:res=ids;best=key
        yield k,res
def ds(ids):return '|'.join(short[z] for z in ids)
def union(M,idx):return M[:,list(idx)].any(1)
def validstats(R,C,ids):
    u,v=union(R,ids),union(C,ids)
    return (int(u.sum()),int(v.sum()),int(u.sum()-v.sum()))
anchors=[short.index(t) for t in ['05-18','06-22','07-17']]
cand=[t for t in range(D) if t not in anchors]
checks=[];res=[];conditional=[];oofR=np.zeros_like(A,bool);oofC=oofR.copy()
for q in [.95,.90,.975]:
    for region,(train,test) in folds.items():
        threshold=np.quantile(B[train],q)
        R=A>threshold;C=B>threshold
        if q==.95:oofR[test]=R[test];oofC[test]=C[test]
        for k,ids in combos(R[train],C[train],range(1,6) if q==.95 else [1,2]):
            stats=validstats(R[test],C[test],ids)
            checks.append((q,region,k,train.sum(),test.sum(),threshold,ds(ids),*stats))
            if q==.95:
                for sid,u,v in zip(m.segment[test],union(R[test],ids),union(C[test],ids)):
                    res.append((sid,region,k,ds(ids),int(u),int(v)))
        if q!=.95:continue
        blind=next(combos(R[train],C[train],[1],cand))[1][0]
        for a in anchors:
            def key(b):
                r,c,net=validstats(R[train],C[train],[a,b])
                return net,r
            best=max(cand,key=key)
            for method,b in [('alone',None),('blind',blind),('conditional',best)]:
                ids=[a] if b is None else [a,b]
                conditional.append((region,short[a],method,'' if b is None else short[b],test.sum(),*validstats(R[test],C[test],ids)))
cc=['reference_hits','control_hits','difference']
cv=pd.DataFrame(checks,columns=['quantile','test_block','k','n_train','n_test','threshold','dates_MM_DD',*cc])
cv.to_csv(out/'spatial_cv.csv',index=False);print(cv[cv['quantile']==.95].to_string(index=False));print(cv.groupby(['quantile','k'])[cc].sum())
cond=pd.DataFrame(conditional,columns=['test_block','anchor','method','second','n',*cc]);cond.to_csv(out/'anchors.csv',index=False);print(cond.groupby(['anchor','method'])[cc].sum());print(cond.groupby('method')[cc].sum())
rr=pd.DataFrame(res,columns=['segment','block','k','dates','hit','pseudo']).merge(m[['segment','group','pair']])
rr.to_csv(out/'predictions.csv',index=False)
print(rr.groupby(['group','k'])[['hit','pseudo']].agg(['sum','size']))
write_score(oofR.astype(int),'visibility.csv');write_score(oofC.astype(int),'control_flags.csv')
print('never',m[~oofR.any(1)].group.value_counts(), 'any control',oofC.any(1).sum())
print('descriptive maxima')
for k in [1,2]:
    ids=max(it.combinations(range(D),k),key=lambda ids:validstats(oofR,oofC,ids)[::2]);print(k,ds(ids),validstats(oofR,oofC,ids))
print('anchors by split',cond[cond.method!='alone'].to_string(index=False))
extra=[]
for q in [.90,.95,.975]:
    for region,(train,test) in folds.items():
        threshold=np.quantile(B[train],q)
        R=A>threshold;C=B>threshold
        def criterion(ids):
            r,c,net=validstats(R[train],C[train],ids)
            return net,r
        first=max(range(D),key=lambda d:criterion([d]))
        for a in range(D):
            pool=[t for t in range(D) if t!=a]
            blind=max(pool,key=lambda t:criterion([t]))
            aware=max(pool,key=lambda t:criterion([a,t]))
            for method,b in [('one',None),('blind',blind),('aware',aware)]:
                ids=[a] if b is None else [a,b]
                extra.append((q,region,test.sum(),short[a],a==first,method,'' if b is None else short[b],*validstats(R[test],C[test],ids)))
extra=pd.DataFrame(extra,columns=['q','block','n','first','first_best','method','second',*cc])
extra.to_csv(out/'all_anchors.csv',index=False)
print('nested',extra[extra.first_best].groupby(['q','method'])[cc].sum())
print('all starts',extra.groupby(['q','method'])[cc].sum())
print(extra[(extra.q==.95)&extra.first_best].to_string(index=False))
u=extra.loc[extra.q==.95].groupby(['first','method']).difference.sum().unstack()
print('wins',np.sign(u.aware-u.blind).value_counts())
print('fixed pair',[(j,validstats(oofR,oofC,[short.index(j)])) for j in ['05-28','07-09']])
