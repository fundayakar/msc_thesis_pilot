"""Fixed matched spatial negative-control audit; no tuning from observed hits."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import ndimage as nd

OUT=Path('parallel_results');OUT.mkdir(exist_ok=True)
ARCH=pd.read_csv('boundary_audit/sections.csv').set_index('segment')
DATED=pd.read_csv('boundary_audit/by_date.csv')
META=pd.read_csv('prior/segment_audit.csv').set_index('segment')
G=np.load('control_geom.npz');P=G['probes'];paths=G['path']
REF=np.load('edge_ref.npz')['per'].astype(bool)
IDS=np.load('ids.npy')
DATES=pd.read_csv('upload/Adams_S2_2025_dates.csv').query('selected==1').date.tolist()
STACK=[im for p in ('P1','P2') for im in np.load(p+'_10m.npy',mmap_mode='r')]
assert len(DATES)==len(STACK)==33
valid=np.ones_like(REF)
for im in STACK:valid&=(im!=-9999).all(axis=0)
guard=nd.distance_transform_edt(~REF)

def cells(xy):
    return np.floor((5192000-xy[...,1])/10).astype(int),np.floor((xy[...,0]-338000)/10).astype(int)

def tensor(im):
    a,b,c=0,0,0
    for band in im:
        dy,dx=np.gradient(nd.gaussian_filter(np.maximum(band,0).astype(np.float32)/10000,1,truncate=3))
        a+=dx*dx;b+=dx*dy;c+=dy*dy
    return a,b,c

def edge(t,common):
    a,b,c=t
    mag=np.sqrt(np.maximum(0,(a+c+np.hypot(a-c,2*b))/2))
    direction=np.rint(np.arctan2(2*b,a-c)*2/np.pi).astype('int8')%4
    r=np.zeros_like(mag)
    for k,(dy,dx) in enumerate([(0,1),(1,1),(1,0),(1,-1)]):
        keep=(direction==k)&(mag>=np.roll(mag,(dy,dx),(0,1)))&(mag>np.roll(mag,(-dy,-dx),(0,1)))
        r[keep]=mag[keep]
    return common&(r>=np.quantile(r[common],.95))

rows=[];geometry=[]
for block,(r,c) in dict(NW=(0,0),NE=(0,600),SW=(600,0),SE=(600,600)).items():
    sl=np.s_[r:r+600,c:c+600]
    common=nd.binary_erosion(valid[sl],structure=np.ones((13,13),bool))
    support=nd.binary_erosion(common,structure=np.ones((7,7),bool))
    support_global=np.zeros_like(valid);support_global[sl]=support
    masks=[];tensors=[]
    for im in STACK:
        t=tensor(im[:,sl[0],sl[1]]);tensors.append(t);masks.append(edge(t,common))
    masks.append(edge([sum(m[k] for m in tensors)/33 for k in range(3)],common))
    distances=np.stack([nd.distance_transform_edt(~m) for m in masks])
    def score(n,label,xy,shift,field):
        y,x=cells(xy)
        d=distances[:,y-r,x-c]
        for day,pp in zip(DATES+['fusion33'],d):
            rows.append([n,block,int(META.at[n,'pair']),label,day,(pp<=1).sum(),(pp<=2).sum()])
        for k,(xy1,yy,xx) in enumerate(zip(xy,y,x),1):
            geometry.append([n,block,label,k,*xy1,int(yy),int(xx),shift,field])
        return d
    def inside(xy,fields):
        y,x=cells(xy)
        if not ((0<=y)&(y<1200)&(0<=x)&(x<1200)).all():return 0
        ids=IDS[y,x]; f=ids[0]
        # No probe/path point outside support or inside a mapped outline's
        # 20 m neighbourhood. Extra half-ish pixel guard for rasterisation.
        return int(f) if f in fields and (ids==f).all() and support_global[y,x].all() and (guard[y,x]>=2.5).all() else 0
    for n in ARCH.index[ARCH.block==block]:
        p,norm=P[n-1];path=paths[n-1];m=META.loc[n];fields=(m.fid_a,m.fid_b)
        rr=score(n,'reference',p,0,0)
        assert np.array_equal((rr[:-1]<=2).sum(axis=1),DATED[DATED.segment==n].matched_at_20m)
        assert (rr[-1]<=2).mean()==ARCH.at[n,'fusion_33']
        chord=p[-1]-p[0]; normal=chord[::-1]*[1,-1]/np.linalg.norm(chord)
        # Two possible flanks. One per flank, with 50,40,60 order fixed
        # before inspecting matches. Rigid shift preserves exact geometry.
        for side,lab in [(1,'near_plus'),(-1,'near_minus')]:
            for dist in [50,40,60]:
                offset=side*dist*normal; field=inside(path+offset,fields)
                if field:
                    score(n,lab,p+offset,side*dist,field);break
        # Reconstruct centreline of the previous strip-band control (+/-60 m
        # locally), not a new random draw. Apply the same conservative guard.
        side=1 if m.control_index==2 else -1
        ctrl=p+side*60*norm
        interp=np.stack([np.interp(np.arange(-45,46),np.arange(-45,50,10),v) for v in ctrl.T],axis=1)
        field=inside(interp,fields)
        if field:score(n,'legacy_interior',ctrl,side*60,field)
    print('Reproduced archived section matches:',block,flush=True)

D=pd.DataFrame(rows,columns=['segment','block','pair','line','date','hits10','hits20'])
GEOM=pd.DataFrame(geometry,columns=['segment','block','line','probe','easting','northing','row','col','offset_m','field'])
D.to_csv(OUT/'matches_by_date.csv',index=False);GEOM.to_csv(OUT/'probes.csv',index=False)
single=D[D.date!='fusion33'].copy()
summ=D[D.date=='fusion33'][['segment','block','pair','line','hits10','hits20']].rename(columns={'hits10':'fusion10','hits20':'fusion20'})
for tol in [10,20]:
    flags=single[f'hits{tol}'].ge(5)
    single[f'n{tol}']=flags
    single[f'consecutive{tol}']=flags & flags.groupby([single.segment,single.line]).shift(1,fill_value=False)
summ=summ.merge(single.groupby(['segment','line'])[['n10','n20','consecutive10','consecutive20']].sum().reset_index(),on=['segment','line'])
summ.to_csv(OUT/'line_summary.csv',index=False)
stats=[];matched=[]
rng=np.random.default_rng(20251212)
def calc(data,flavour,condition,tol,need):
    yes=(data[f'n{tol}']>=need) if need else (data[f'consecutive{tol}']>=1)
    data=data.assign(hit=yes.astype(float))
    if condition=='missed20':data=data[data.fusion20<5]
    re=data.query("line=='reference'").set_index('segment')
    ct=data[data.line.str.startswith('near_') if flavour.startswith('near') else data.line.eq('legacy_interior')]
    if flavour=='near_both':ct=ct[ct.groupby('segment').line.transform('size')==2]
    z=re[['block','pair','hit']].join(ct.groupby('segment').hit.mean().rename('control'),how='inner')
    z=z.rename(columns={'hit':'reference'});z['diff']=z.reference-z.control
    g=z.groupby('pair')['diff'].agg(['sum','size']).to_numpy()
    if len(g)>1:
        samples=g[rng.integers(0,len(g),size=(10000,len(g)))].sum(axis=1)
        lo,hi=np.percentile(samples[:,0]/samples[:,1],[2.5,97.5])
    else:lo=hi=np.nan
    for block,v in [('all',z),*list(z.groupby('block'))]:
        stats.append([flavour,condition,tol,need,block,len(v),v.pair.nunique(),v.reference.sum(),v.control.sum(),v['diff'].mean(),lo if block=='all' else np.nan,hi if block=='all' else np.nan])
    if condition=='missed20' and need==2 and flavour=='near':
        matched.append(z.assign(tol=tol,eligible_flanks=ct.groupby('segment').size()))
for c in ['near','legacy','near_both']:
    for cond in ['missed20','all']:
        for tol in [20,10]:
            for n in [1,2,3,0]:calc(summ,c,cond,tol,n)
S=pd.DataFrame(stats,columns=['control','cohort','tolerance_m','required_dates_0_adjacent','block','sections','field_pairs','reference_hits','control_weighted_hits','difference','ci_low','ci_high'])
S.to_csv(OUT/'comparison.csv',index=False)
pd.concat(matched).to_csv(OUT/'matched_primary.csv')
print(S.query("cohort=='missed20' and required_dates_0_adjacent==2").to_string(index=False))
