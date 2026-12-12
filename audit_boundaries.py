"""Run after reference_edges.py, with both prior and edges_out packages present."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import ndimage as nd

out=Path('boundary_audit');out.mkdir(exist_ok=True)
old=pd.read_csv('edges_out/segment_recall.csv').pivot(index='segment',columns='method',values='fraction_within20m')
ref=np.load('edge_ref.npz')
sections=ref['sections']
audit=pd.read_csv('prior/segment_audit.csv').set_index('segment').loc[old.index]
q=pd.read_csv('prior/spatial_cv.csv').query('quantile==.95 and k==1').set_index('test_block').threshold
old_con=pd.read_csv('prior/reference_contrast.csv').set_index('segment')
dates=pd.read_csv('upload/Adams_S2_2025_dates.csv').query('selected==1').date.tolist()
stack=[im for p in ('P1','P2') for im in np.load(p+'_10m.npy',mmap_mode='r')]
assert len(dates)==len(stack)==33
valid=np.ones_like(ref['per'],bool)
for im in stack:valid&=(im!=-9999).all(axis=0)
saved=pd.read_csv('edges_out/dates.csv').pivot(index='block',columns='method',values='dates_MM_DD')
maps={};rec=[]
def ridge(im):
    a,b,c=0,0,0
    for band in im:
        dy,dx=np.gradient(nd.gaussian_filter(np.maximum(band,0).astype(np.float32)/10000,1,truncate=3))
        a+=dx*dx;b+=dx*dy;c+=dy*dy
    mag=np.sqrt(np.maximum(0,(a+c+np.hypot(a-c,2*b))/2))
    direction=np.rint(np.arctan2(2*b,a-c)*2/np.pi).astype('int8')%4
    r=np.zeros_like(mag)
    for k,(dy,dx) in enumerate([(0,1),(1,1),(1,0),(1,-1)]):
        keep=(direction==k)&(mag>=np.roll(mag,(dy,dx),(0,1)))&(mag>np.roll(mag,(-dy,-dx),(0,1)))
        r[keep]=mag[keep]
    return r,direction

for key,(row,col) in dict(NW=(0,0),NE=(0,600),SW=(600,0),SE=(600,600)).items():
    sl=np.s_[row:row+600,col:col+600]
    common=nd.binary_erosion(valid[sl],structure=np.ones((13,13),bool))
    ids=audit.index[audit.block==key]
    iy,ix=sections[ids-1].transpose(1,0,2);iy=iy-row;ix=ix-col
    # Estimate the signed normal to each 90 m reference chord (column,row).
    slope=np.stack([ix[:,-1]-ix[:,0],iy[:,-1]-iy[:,0]],axis=1)
    normal=np.stack([-slope[:,1],slope[:,0]],axis=1)
    normal=normal/np.linalg.norm(normal,axis=1)[:,None]
    normal_dir=np.rint(np.arctan2(normal[:,1],normal[:,0])*4/np.pi).astype(int)%4
    offsets=np.arange(-5,6)
    sy=np.clip(iy[:,:,None]+np.rint(normal[:,1,None,None]*offsets[None,None,:]).astype(int),0,599)
    sx=np.clip(ix[:,:,None]+np.rint(normal[:,0,None,None]*offsets[None,None,:]).astype(int),0,599)
    for d,im in zip(dates,stack):
        r,direction=ridge(im[:,sl[0],sl[1]])
        threshold=np.quantile(r[common],.95);assert threshold>0
        mask=common&(r>=threshold)
        maps[key,d]=np.packbits(mask)
        distance=nd.distance_transform_edt(~mask)[iy,ix]
        # Parallel-ridge screen for offsets. Direction may differ from the
        # chord normal by one 45-degree bin. Only look in the same local strips.
        dn=(direction[sy,sx]-normal_dir[:,None,None])%4
        pr=np.where(common[sy,sx]&(dn!=2),r[sy,sx]/threshold,0)
        for i,n in enumerate(ids):
            near=int((distance[i]<=2).sum())
            off=[int((pr[i,:,j:j+2].max(axis=1)>=1).sum()) for j in (0,1,8,9)]
            rec.append(dict(segment=n,block=key,date=d,matched_at_20m=near,
                            matched_at_30m=int((distance[i]<=3).sum()),
                            matched_at_50m=int((distance[i]<=5).sum()),
                            contrast=float(old_con.at[n,d]),contrast_threshold=q[key],
                            parallel_ridge_30_to_50m=max(off)))

tab=pd.DataFrame(rec)
for k in saved.index:
    d='2025-'+saved.at[k,'single']
    rep=tab.query('block==@k and date==@d').set_index('segment').matched_at_20m/10
    assert rep.equals(old.loc[rep.index,'single'].rename(rep.name))

new=audit[['pair','block','x','y','crop_a','crop_b','group']].copy()
new['anchor']=old.single
new['pair_fusion']=old.spectral_aware
new['fusion_33']=old.all_dates
for col in ('anchor','pair_fusion','fusion_33'):
    new[col+'_half']=new[col]>=.5
ranked=tab.sort_values(['matched_at_20m','contrast','date'],ascending=[False,False,True])
best=ranked.drop_duplicates('segment').set_index('segment')
new['best_single_date']=best.date
new['best_single_hits']=best.matched_at_20m
new['dates_ge_half']=tab.matched_at_20m.ge(5).groupby(tab.segment).sum()
new['dates_high_contrast']=tab.contrast.gt(tab.contrast_threshold).groupby(tab.segment).sum()
new['max_30m']=tab.groupby('segment').matched_at_30m.max()
new['max_50m']=tab.groupby('segment').matched_at_50m.max()
new['parallel_offset_dates']=tab.parallel_ridge_30_to_50m.ge(5).groupby(tab.segment).sum()
new['fusion_status']=np.select(
    [new.anchor_half&new.fusion_33_half,new.anchor_half, new.fusion_33_half],
    ['retained','lost','gained'],default='missed_both')
new['raster_evidence']=np.select([new.best_single_hits.ge(5),new.dates_high_contrast.gt(0)],
    ['single_date_detection','contrast_only'],default='neither_test')
new.to_csv(out/'sections.csv')
tab.to_csv(out/'by_date.csv',index=False)
checks=[]
for n in (4,5,6,7):
    missed=new[new.fusion_33<n/10]
    checks.append([n,len(missed),missed.best_single_hits.ge(n).sum()])
pd.DataFrame(checks,columns=['probes_required_of_10','missed_by_33','recovered_by_any_single']).to_csv(out/'sensitivity.csv',index=False)

print(pd.crosstab(new.fusion_status,new.raster_evidence))
print(pd.crosstab(new.fusion_status,new.group))
miss=new[~new.fusion_33_half]
print('Misses by group and evidence',pd.crosstab(miss.group,miss.raster_evidence))
print('Offset checks',pd.crosstab(miss.raster_evidence,[miss.max_50m>=5,miss.parallel_offset_dates>=1]))
print('Anchor/pair',pd.crosstab(new.anchor_half,new.pair_fusion_half))
print('Pair companion rescue among fusion failures')
for k in saved.index:
    dates2=['2025-'+d for d in saved.at[k,'spectral_aware'].split('|')]
    sub=tab.query('block==@k and date in @dates2').pivot(index='segment',columns='date',values='matched_at_20m')
    paired=new.loc[sub.index,'pair_fusion_half']
    print(k,((sub[dates2[0]]<5)&(sub[dates2[1]]>=5)&~paired).sum(),((sub[dates2[0]]<5)&(sub[dates2[1]]>=5)&paired).sum())

# Examples selected by explicit reproducible criteria. Use the same stretch across dates.
lost=new.query("fusion_status=='lost'").sort_values(['anchor','fusion_33'],ascending=[False,True]).iloc[0]
weak=new.query("fusion_status=='missed_both' and raster_evidence=='neither_test'").sort_values(['max_50m','best_single_hits']).iloc[0]
selections=[lost,weak]
fig,axes=plt.subplots(2,3,figsize=(10.2,7.0))
for j,item in enumerate(selections):
    n=int(item.name); k=item.block
    br,bc={'NW':(0,0),'NE':(0,600),'SW':(600,0),'SE':(600,600)}[k]
    yy,xx=sections[n-1]; a,b=int(yy.mean()),int(xx.mean()); half=17
    sl=np.s_[a-half:a+half+1,b-half:b+half+1]
    imdates=['2025-'+saved.at[k,'single'],item.best_single_date]
    if j==0:
        alt=ranked[(ranked.segment==n)&(ranked.date!=imdates[0])]
        imdates[1]=alt.date.iloc[0]
    rgb=[stack[dates.index(d)][[3,2,1],sl[0],sl[1]].astype(float)/10000 for d in imdates]
    rgb=[np.clip((p.transpose(1,2,0)-.025)/.45,0,1)**.85 for p in rgb]
    for i in range(3):
        ax=axes[j,i]
        if i<2:
            ax.imshow(rgb[i],interpolation='nearest')
            m=np.unpackbits(maps[k,imdates[i]],count=360000).reshape(600,600)
            loc=m[a-half-br:a+half+1-br,b-half-bc:b+half+1-bc]
            dy,dx=np.where(loc)
            ax.scatter(dx,dy,s=6,c='#62edff',marker='s',linewidths=0)
            hits=int(tab[(tab.segment==n)&(tab.date==imdates[i])].matched_at_20m.iloc[0])
            ax.set_title(('First date' if i==0 else 'Best other date' if j==0 else 'Best date')+f' · {imdates[i][5:]}\n{hits}/10 probes matched')
        else:
            ax.imshow(np.full((2*half+1,2*half+1),0.17),cmap='gray',vmin=0,vmax=1)
            dy,dx=np.where(ref['per'][sl])
            ax.scatter(dx,dy,s=6,c='#9e9e9e',marker='s',linewidths=0)
            ax.set_title(f'33-date fusion\n{int(round(item.fusion_33*10))}/10 probes matched')
            # The archived five-band GeoTIFF holds the 33-date fusion; load via caller's GDAL extraction.
            fuse=np.load('audit_fusion.npy',mmap_mode='r')[sl]
            dy,dx=np.where(fuse==1)
            ax.scatter(dx,dy,s=6,c='#62edff',marker='s',linewidths=0)
        ax.scatter(xx-b+half,yy-a+half,facecolors='none',edgecolors='#ffd273',s=26,lw=1)
        ax.set_xticks([]);ax.set_yticks([]); ax.set_xlim(-.5,2*half+.5);ax.set_ylim(2*half+.5,-.5)
    axes[j,0].set_ylabel(f"Section {n}\n"+('Lost after fusion' if j==0 else 'Weak evidence throughout'))
    print('example:',n,imdates,item[['anchor','fusion_33','best_single_hits','dates_high_contrast','max_50m']].to_dict())
fig.suptitle('Why an agricultural boundary can be missed',fontsize=16)
fig.text(.5,.02,'False colour: NIR / red / green   ·   Cyan: detected edges   ·   Gold: reference probes   ·   Grey: reference outlines',ha='center',fontsize=10)
fig.tight_layout(rect=[0,.06,1,.94])
fig.savefig(out/'Adams_boundary_audit.png',dpi=150)
