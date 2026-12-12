"""Build evaluation references only; never passed to the image edge detector."""
import sys
sys.path.insert(0,'prior')
from extract import features,rect,lines,chains,out,crops,gdal,ogr,itertools,np
import csv
layers=ogr.GetDriverByName('Memory').CreateDataSource('')
def layer(name):
    return layers.CreateLayer(name,srs=out,geom_type=ogr.wkbLineString)
per=layer('perimeters'); shared=layer('shared')
def add(l,g):
    f=ogr.Feature(l.GetLayerDefn());f.SetGeometry(g);l.CreateFeature(f)
for g in features.values():
    for ln in lines(g.Boundary()):add(per,ln)
sections=[]
for i,j in itertools.combinations(sorted(features),2):
    a,b=features[i],features[j]
    if not a.Intersects(b):continue
    q=a.Boundary().Intersection(b.Boundary()).Intersection(rect)
    if sum(l.Length() for l in lines(q))<100:continue
    for ln in lines(q):add(shared,ln)
    for xy in chains(q):
        s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))]
        n=int(s[-1]//100)
        for z in range(n):
            c=(s[-1]-100*n)/2+50+100*z
            d=c+np.arange(-45,50,10)
            x,y=[np.interp(d,s,k) for k in xy.T]
            sections.append(np.stack([np.floor((5192000-y)/10),np.floor((x-338000)/10)]).astype(int))
def raster(l):
    ds=gdal.GetDriverByName('MEM').Create('',1200,1200,1,gdal.GDT_Byte)
    ds.SetGeoTransform((338000,10,0,5192000,0,-10));ds.SetProjection(out.ExportToWkt())
    gdal.RasterizeLayer(ds,[1],l,burn_values=[1]);return ds.ReadAsArray()
np.savez('edge_ref.npz',per=raster(per),shared=raster(shared),sections=sections)
