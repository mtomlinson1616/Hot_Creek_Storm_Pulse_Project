from osgeo import ogr,gdal,osr
import numpy as np, collections, glob
gdal.UseExceptions()
d=ogr.Open('work/Default.gdb')
p=ogr.Open(glob.glob('work/**/globalwatershedpoint.shp',recursive=True)[0]); point=p.GetLayer().GetNextFeature().GetGeometryRef().Clone() if False else None
l=p.GetLayer(); f=l.GetNextFeature(); point=f.GetGeometryRef().Clone(); print('shape point',point.ExportToWkt(),l.GetSpatialRef())
r=gdal.Open('work/hotc_pp_rast'); gt=r.GetGeoTransform(); band=r.GetRasterBand(1); nodata=band.GetNoDataValue()
for y in range(0,r.RasterYSize,256):
 a=band.ReadAsArray(0,y,r.RasterXSize,min(256,r.RasterYSize-y)); yy,xx=np.where(a!=nodata)
 for row,col in zip(yy,xx): print('raster point',col,row+y,a[row,col],gt[0]+(col+.5)*gt[1],gt[3]+(row+y+.5)*gt[5])
for l in d:
 print(l.GetName())
 starts=collections.Counter(); ends=collections.Counter(); by={}; geom={}; order=collections.Counter()
 for f in l:
  u,v=f['from_node'], f['to_node']; starts[u]+=1; ends[v]+=1; by.setdefault(u,[]).append(v); geom[f['arcid']]=f.GetGeometryRef().Clone(); order[f['grid_code']]+=1
 print('orders',order,'node IDs',len(starts|ends),'outdegree',collections.Counter(starts.values()),'terminal nodes',len(set(ends)-set(starts)),'arc IDs',len(geom))
 near=sorted((g.Distance(point),i) for i,g in geom.items())[:5]; print('near shape point',near)
 for _ , i in near[:3]:
  l.ResetReading(); l.SetAttributeFilter(f'arcid = {i}')
  for f in l:
   g=f.GetGeometryRef().GetGeometryRef(0)
   print('near arc',i, f['from_node'],f['to_node'],g.GetPoint_2D(0),g.GetPoint_2D(g.GetPointCount()-1))
 l.SetAttributeFilter(None)
