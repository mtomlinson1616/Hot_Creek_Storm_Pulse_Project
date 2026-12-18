from osgeo import gdal,ogr,osr
from collections import defaultdict,Counter,deque
import math,numpy as np,glob,json,csv,os
gdal.UseExceptions()
d=ogr.Open('work/Default.gdb'); l=d.GetLayerByName('HotC_SynthStr_30k_Clip')
srs=l.GetSpatialRef(); srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
utm=osr.SpatialReference();utm.ImportFromEPSG(32611);utm.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
tr=osr.CoordinateTransformation(srs,utm)
dem=gdal.Open('work/hotc_fill'); b=dem.GetRasterBand(1); gt=dem.GetGeoTransform(); nd=b.GetNoDataValue()
blocks={}
def elevation(pt):
 x,y=pt
 col=math.floor((x-gt[0])/gt[1]); row=math.floor((y-gt[3])/gt[5])
 if not(0<=col<dem.RasterXSize and 0<=row<dem.RasterYSize):return None
 key=(col//256,row//16)
 if key not in blocks:
  i,j=key[0]*256,key[1]*16; blocks[key]=b.ReadAsArray(i,j,min(256,dem.RasterXSize-i),min(16,dem.RasterYSize-j))
 z=float(blocks[key][row%16,col%256]); return z if np.isfinite(z) and not np.isclose(z,nd,rtol=1e-7) else None
rows=[]; edge={}; incoming=defaultdict(list); nodecoords=defaultdict(list)
for f in l:
 g=f.GetGeometryRef().Clone(); assert g.GetGeometryCount()==1
 line=g.GetGeometryRef(0); a=line.GetPoint_2D(0); z=line.GetPoint_2D(line.GetPointCount()-1)
 u,v=f['from_node'],f['to_node']; nodecoords[u].append(a);nodecoords[v].append(z)
 g.Transform(tr); length=g.GetGeometryRef(0).Length()
 zu,zd=elevation(a), elevation(z)
 slope=(zu-zd)/length if zu is not None and zd is not None and length>0 else None
 row=dict(arcid=f['arcid'],stream_order=f['grid_code'],from_node=u,to_node=v,length_m=length,z_up_m=zu,z_down_m=zd,slope_m_m=slope,reach_time_h=length/7200)
 rows.append((row,g));edge[u]=row;incoming[v].append(row)
term=set(incoming)-set(edge); print('term',term)
assert len(term)==1; outlet=next(iter(term)); dist={outlet:0.}; queue=deque([outlet])
while queue:
 v=queue.popleft()
 for r in incoming[v]:
  u=r['from_node']; assert u not in dist
  dist[u]=dist[v]+r['length_m']; queue.append(u)
assert len(dist)==len(rows)+1, (len(dist),len(rows))
longest={}; pending={n:len(incoming[n]) for n in dist}; queue=deque(n for n in dist if pending[n]==0)
while queue:
 u=queue.popleft(); longest.setdefault(u,0.)
 if u in edge:
  r=edge[u];v=r['to_node'];longest[v]=max(longest.get(v,0.),longest[u]+r['length_m']);pending[v]-=1
  if pending[v]==0:queue.append(v)
for r,g in rows:
 u,v=r['from_node'],r['to_node']
 r.update(distance_to_outlet_up_m=dist[u],distance_to_outlet_down_m=dist[v],time_to_outlet_up_h=dist[u]/7200,time_to_outlet_down_h=dist[v]/7200,longest_upstream_path_to_down_m=longest[v],longest_upstream_path_to_down_h=longest[v]/7200)
a=nodecoords[outlet][0]; print('outlet',outlet,a)
deviations=[]
for n,pts in nodecoords.items():
 p0=tr.TransformPoint(*pts[0]); deviations.extend(math.hypot(tr.TransformPoint(*p)[0]-p0[0],tr.TransformPoint(*p)[1]-p0[1]) for p in pts)
slopes=[r['slope_m_m'] for r,g in rows if r['slope_m_m'] is not None]
stats=dict(reaches=len(rows),nodes=len(dist),terminal_nodes=len(term),outlet_node=outlet,outlet_lon=a[0],outlet_lat=a[1],node_max_gap_m=max(deviations),headwater_nodes=sum(not incoming[n] for n in dist),total_length_km=sum(r['length_m'] for r,g in rows)/1000,longest_flow_path_km=max(dist.values())/1000,max_travel_time_h=max(dist.values())/7200,assumed_velocity_m_s=2,max_order=max(r['stream_order'] for r,g in rows),orders=dict(Counter(r['stream_order'] for r,g in rows)),missing_slope=len(rows)-len(slopes),negative_slope=sum(s<0 for s in slopes),flat_slope=sum(s==0 for s in slopes),median_slope=float(np.median(slopes)),min_slope=min(slopes),max_slope=max(slopes))
print(json.dumps(stats,indent=2))
os.makedirs('out',exist_ok=True)
path='out/Hot_Creek_Routing_Network.gpkg'; drv=ogr.GetDriverByName('GPKG')
if os.path.exists(path):os.remove(path)
o=drv.CreateDataSource(path);lay=o.CreateLayer('reaches',utm,ogr.wkbMultiLineString)
fields=list(rows[0][0])
for i,k in enumerate(fields):lay.CreateField(ogr.FieldDefn(k, ogr.OFTInteger if i<4 else ogr.OFTReal))
lay.StartTransaction()
for row,g in rows:
 f=ogr.Feature(lay.GetLayerDefn())
 for k,v in row.items():
  if v is not None:f.SetField(k,v)
 f.SetGeometry(g);lay.CreateFeature(f)
lay.CommitTransaction()
for name,shp in [('watershed','globalwatershed.shp'),('streamstats_point','globalwatershedpoint.shp')]:
 ds=ogr.Open(glob.glob('work/**/'+shp,recursive=True)[0]);src=ds.GetLayer();srcs=src.GetSpatialRef();srcs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
 transform=osr.CoordinateTransformation(srcs,utm)
 out=o.CreateLayer(name,utm,src.GetGeomType())
 for sf in src:
  g=sf.GetGeometryRef().Clone();g.Transform(transform)
  ff=ogr.Feature(out.GetLayerDefn());ff.SetGeometry(g);out.CreateFeature(ff)
out=o.CreateLayer('routing_outlet',utm,ogr.wkbPoint)
g=ogr.Geometry(ogr.wkbPoint);g.AddPoint_2D(*a);g.Transform(tr)
ff=ogr.Feature(out.GetLayerDefn());ff.SetGeometry(g);out.CreateFeature(ff)
out=o.CreateLayer('raster_pour_point',utm,ogr.wkbPoint)
g=ogr.Geometry(ogr.wkbPoint);g.AddPoint_2D(-118.81516420365101,37.669213753651995);g.Transform(tr)
ff=ogr.Feature(out.GetLayerDefn());ff.SetGeometry(g);out.CreateFeature(ff)
o=None
with open('out/Hot_Creek_Reach_Attributes.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(row for row,g in rows)
with open('work/network_stats.json','w') as f:json.dump(stats,f,indent=2)
