"""Run with GDAL Python bindings; input files in upload/."""
from osgeo import ogr,osr,gdal
import itertools, csv, collections, numpy as np, os
ogr.UseExceptions();gdal.UseExceptions()
rows=[r for r in csv.DictReader(open('upload/Adams_S2_2025_dates.csv')) if r['selected']=='1']
for p in ['P1','P2']:
    a=gdal.Open('upload/Adams_S2_2025_'+p+'.tif')
    rr=[x for x in rows if x['file'].endswith(p)]
    assert a.GetGeoTransform()==(338000,10,0,5192000,0,-10) and a.GetSpatialRef().GetAuthorityCode(None)=='32611'
    assert [a.GetRasterBand(i+1).GetDescription() for i in range(a.RasterCount)]==['D'+x['date'].replace('-','')+'_'+z for x in rr for z in x['band_order'].split('|')]
    if not os.path.exists(p+'_10m.npy'):
        m=a.ReadAsArray(); assert not m[:,1200:,:].any()
        np.save(p+'_10m.npy',m[:,:1200,:].reshape(len(rr),6,1200,1200)[:,:4]);del m
db=ogr.Open('stage/2025WSDACropDistribution.gdb')
ly=db.GetLayer(0);tb=db.GetLayer(1)
out=osr.SpatialReference();out.ImportFromEPSG(32611)
tr=osr.CoordinateTransformation(ly.GetSpatialRef(),out)
rect=ogr.CreateGeometryFromWkt('POLYGON ((338000 5180000,350000 5180000,350000 5192000,338000 5192000,338000 5180000))')
clip=rect.Clone();clip.Segmentize(100);clip.Transform(osr.CoordinateTransformation(out,ly.GetSpatialRef()));ly.SetSpatialFilter(clip)
features={};crops={}
for f in ly:
    i=f.GetFID(); t=tb.GetFeature(i)
    assert all(f[k]==t[k] for k in ['Shape_Area','Shape_Length','County','CropGroup'])
    if (f['LastSurveyDate'] or '')[:4]!='2025' or f['DataSource']!='WSDA' or f['Irrigation'] in ('None','Unknown',None,''):continue
    if f['CropGroup'] not in ['Cereal Grain','Vegetable','Hay/Silage','Seed','Herb','Oilseed','Melon'] or t['CropType'] in ['Unknown','Wheat Fallow'] or f['Shape_Area']<20000:continue
    g=f.GetGeometryRef().Clone();g.Transform(tr)
    if not g.IsValid() or g.Buffer(-25).IsEmpty():continue
    features[i]=g;crops[i]=t['CropType']
print('Eligible fields',len(features))
def lines(g):
    if g.GetGeometryName()=='LINESTRING':yield g
    elif g.GetGeometryName() in ['MULTILINESTRING','GEOMETRYCOLLECTION']:
        for l in g:yield from lines(l)
def chains(g):
    edges=collections.defaultdict(set)
    for ln in lines(g):
        v=ln.GetPoints()
        for a,b in zip(v,v[1:]):
            if a!=b: edges[a].add(b); edges[b].add(a)
    while any(edges.values()):
        start=min((x for x,v in edges.items() if len(v)==1),default=None)
        if start is None:start=min(x for x,v in edges.items() if v)
        u=start; path=[u]
        while edges[u]:
            v=min(edges[u]);edges[u].remove(v);edges[v].remove(u);path.append(v);u=v
            if u==start or len(edges[u])!=1:break
        yield np.array(path)
ds=gdal.GetDriverByName('MEM').Create('',1200,1200,1,gdal.GDT_Int32)
ds.SetGeoTransform((338000,10,0,5192000,0,-10));ds.SetProjection(out.ExportToWkt())
mem=ogr.GetDriverByName('Memory').CreateDataSource('');ml=mem.CreateLayer('field',srs=out)
ml.CreateField(ogr.FieldDefn('id',ogr.OFTInteger))
for i,g in features.items():
    f=ogr.Feature(ml.GetLayerDefn());f['id']=i;f.SetGeometry(g);ml.CreateFeature(f)
gdal.RasterizeLayer(ds,[1],ml,options=['ATTRIBUTE=id'])
ids=ds.ReadAsArray();np.save('ids.npy',ids)
samples=[]; pairs=[]
for i,j in itertools.combinations(sorted(features),2):
    a,b=features[i],features[j]
    if not a.Intersects(b):continue
    q=a.Boundary().Intersection(b.Boundary()).Intersection(rect)
    length=sum(l.Length() for l in lines(q))
    if length<100:continue
    k=len(pairs);pairs.append([k,i,j,crops[i],crops[j],round(length,2)])
    for xy in chains(q):
        s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))]
        if s[-1]<100:continue
        n=int(s[-1]//100)
        def at(u):return np.array([np.interp(u,s,c) for c in xy.T]).T
        for z in range(n):
            c=(s[-1]-100*n)/2+50+100*z
            d=c+np.arange(-45,50,10); base=at(d)
            tang=at(d+5)-at(d-5);normal=tang[:,::-1]*[1,-1];normal/=np.linalg.norm(normal,axis=1)[:,None]
            # two 10 m strips per side, with a one-pixel gap to each line
            offs=np.array([[-25,-15,15,25],[-85,-75,-45,-35],[35,45,75,85]])
            coords=base[None,None,:,:]+normal[None,None,:,:]*offs[:,:,None,None]
            xx=np.floor((coords[...,0]-338000)/10).astype(int);yy=np.floor((5192000-coords[...,1])/10).astype(int)
            inside=(xx>=0)&(xx<1200)&(yy>=0)&(yy<1200)
            pix=np.where(inside,yy*1200+xx,-1)
            lab=np.where(inside,ids.ravel()[pix],0)
            if (lab[0,0]==j).sum()>(lab[0,0]==i).sum(): left,right=j,i
            else:left,right=i,j
            want=np.array([[left,left,right,right],[left]*4,[right]*4])
            pix[lab!=want[:,:,None]]=-1
            samples.append((k,*at(c),*at(c-45),*at(c+45),pix))
print('pairs',len(pairs),'segments',len(samples))
with open('pairs.csv','w') as h:
    w=csv.writer(h);w.writerow(['pair','fid_a','fid_b','crop_a','crop_b','shared_m']);w.writerows(pairs)
np.savez('samples.npz',loc=np.array([x[:-1] for x in samples]),pix=np.stack([x[-1] for x in samples]))
