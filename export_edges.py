from osgeo import gdal,osr
import numpy as np
p=np.load('predictions_edges.npz')
keys=list(p.files);out=gdal.GetDriverByName('GTiff').Create('edges_out/Adams_edge_maps.tif',1200,1200,len(keys),gdal.GDT_Byte,options=['TILED=YES','COMPRESS=DEFLATE'])
out.SetGeoTransform((338000,10,0,5192000,0,-10))
s=osr.SpatialReference();s.ImportFromEPSG(32611);out.SetProjection(s.ExportToWkt())
for i,k in enumerate(keys):
    assert np.isin(p[k],[0,1,255]).all()
    b=out.GetRasterBand(i+1);b.SetDescription(k);b.SetNoDataValue(255);b.WriteArray(p[k]);b.FlushCache()
out.FlushCache();out=None
