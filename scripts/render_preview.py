import numpy as np,pandas as pd,json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt,matplotlib.colors as colors
from matplotlib.collections import LineCollection
from matplotlib.animation import FFMpegWriter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from collections import defaultdict,deque
from pathlib import Path
p=pd.read_csv('data/event_precipitation_hourly.csv')
q=pd.read_csv('data/event_discharge_15min.csv')
event=pd.read_csv('data/event_metrics.csv').iloc[0]
g=json.load(open('work/reaches.json'))['features']
geom=[np.array(f['geometry']['coordinates'][0])/1000 for f in g]
attrs=pd.DataFrame(f['properties'] for f in g)
boundary=json.load(open('work/watershed.json'))['features'][0]['geometry']
polys=boundary['coordinates'] if boundary['type']=='MultiPolygon' else [boundary['coordinates']]
outlet=np.array(json.load(open('work/outlet.json'))['features'][0]['geometry']['coordinates'])/1000
stats=json.load(open('data/network_stats.json'))
t=np.arange(0,96.001,.25)
# Effective hourly depths are used as a piecewise constant hourly-intensity signal.
pe=p.effective_precip_mm.to_numpy()
src=np.array([pe[min(int(np.floor(h+1e-9)),len(pe)-1)] for h in t])
incoming=defaultdict(list); outgoing={}
for i,r in attrs.iterrows():
 incoming[int(r.to_node)].append(i);outgoing[int(r.from_node)]=i
pending=np.array([len(incoming[int(u)]) for u in attrs.from_node])
queue=deque(np.where(pending==0)[0]); signal=np.zeros((len(g),len(t))); upstream_len=np.zeros(len(g))
def shift(y,dt):return np.interp(t-dt,t,y,left=0,right=0)
processed=0
while queue:
 i=queue.popleft(); r=attrs.iloc[i]; reach=r.length_m; delay=r.reach_time_h; old=incoming[int(r.from_node)]
 weighted=reach*shift(src,delay/2)
 if old:weighted += shift(signal[old].sum(axis=0),delay)
 signal[i]=weighted;upstream_len[i]=reach+upstream_len[old].sum()
 if int(r.to_node) in outgoing:
  j=outgoing[int(r.to_node)];pending[j]-=1
  if pending[j]==0:queue.append(j)
 processed+=1
assert processed==len(g)
norm=np.clip(signal/upstream_len[:,None]/src.max(),0,1)
terminal=attrs.index[attrs.to_node==stats['outlet_node']][0]
outlet_signal=signal[terminal]/upstream_len[terminal]
pd.DataFrame({'elapsed_h':t,'outlet_effective_intensity_mm_h':outlet_signal,'relative_outlet_pulse':norm[terminal,:]}).to_csv('outputs/routed_outlet_signal.csv',index=False)
frames=np.arange(0,len(t),2)
fig=plt.figure(figsize=(16,9),dpi=90,facecolor='#f5f7f8')
gs=fig.add_gridspec(2,2,width_ratios=[1.12,1],height_ratios=[1,1.15],left=.055,right=.963,top=.80,bottom=.155,wspace=.20,hspace=.39)
ax=fig.add_subplot(gs[:,0]); ap=fig.add_subplot(gs[0,1]); aq=fig.add_subplot(gs[1,1],sharex=ap)
for a in (ax,ap,aq):
 a.set_facecolor('white'); a.spines[['top','right']].set_visible(False)
 a.spines[['left','bottom']].set_color('#b4c3cc'); a.tick_params(labelcolor='#455462',color='#b4c3cc',labelsize=10)
fig.text(.055,.95,'HOT CREEK WATERSHED',fontsize=25,weight='bold',color='#152e43')
fig.text(.055,.91,'January 2, 2017  |  Observed storm + modeled channel pulse',fontsize=13,color='#455462')
stamp=fig.text(.963,.94,'',ha='right',fontsize=20,weight='bold',color='#152e43')
stat=fig.text(.963,.905,'',ha='right',fontsize=11,color='#455462')
for poly in polys:
 for ring in poly:
  xy=np.array(ring)/1000
  ax.fill(xy[:,0],xy[:,1],facecolor='#eef1e9',edgecolor='#687d79',linewidth=.9,zorder=1)
widths=.35+(attrs.stream_order.to_numpy()-1)*.22
lc=LineCollection(geom,colors='#a4b5bc',linewidths=widths,zorder=2,capstyle='round')
ax.add_collection(lc)
ax.scatter(*outlet,s=70,c='#e07832',edgecolors='white',linewidths=1.3,zorder=4,label='Routing outlet')
ax.annotate('Outlet',outlet,xytext=(-10,13),textcoords='offset points',ha='right',fontsize=10,weight='bold',color='#8f4b24')
ax.set_aspect('equal');ax.autoscale();ax.set_xticks([]);ax.set_yticks([]);ax.spines[['left','bottom']].set_visible(False)
ax.set_title('Synthetic stream network • Strahler orders 1–7',loc='left',fontsize=13,weight='bold',color='#152e43',pad=12)
# north arrow & scale, coordinates km
xmin,xmax=ax.get_xlim(); ymin,ymax=ax.get_ylim(); 
ax.annotate('N',xy=(xmin+.8,ymax-.55),xytext=(xmin+.8,ymax-2.0),arrowprops=dict(arrowstyle='-|>',color='#455462',lw=1.5),ha='center',color='#455462',weight='bold')
ax.plot([xmin+.8,xmin+5.8],[ymin+.6,ymin+.6],color='#455462',lw=2);ax.text(xmin+3.3,ymin+.83,'5 km',ha='center',color='#455462',fontsize=9)
cmap=colors.LinearSegmentedColormap.from_list('pulse',['#9ed8dc','#34a4bb','#2069a7','#12355a'])
cbax=fig.add_axes([.085,.122,.22,.014]);cb=fig.colorbar(plt.cm.ScalarMappable(norm=colors.Normalize(0,1),cmap=cmap),cax=cbax,orientation='horizontal',ticks=[0,.5,1]);cb.ax.tick_params(labelsize=9);cb.set_label('Relative routed intensity (0–1)',fontsize=9)
fig.text(.065,.055,'Gray: no modeled pulse  •  Width: Strahler order',fontsize=9,color='#455462')
ph=p.relative_hour.to_numpy(); pr=p.precip_mm.to_numpy(); chosen=p.selected_storm.to_numpy()
ap.bar(ph[chosen]+.5,pr[chosen],width=.9,color='#287aa9',label='Selected storm',zorder=3)
ap.bar(ph[~chosen]+.5,pr[~chosen],width=.9,color='#d18c46',label='Other precipitation',zorder=3)
ap.set_ylim(0,14); ap.set_ylabel('Precipitation (mm/h)',fontsize=11);ap.set_title('Hourly precipitation  |  NOAA Mammoth Yosemite Airport',loc='left',fontsize=12,weight='bold',color='#152e43',pad=10)
ap.legend(loc='upper right',frameon=False,fontsize=9);ap.grid(axis='y',color='#e0e5e8',zorder=0)
ap.tick_params(labelbottom=False)
aq.plot(q.relative_hour,q.q_cfs,color='#254d64',lw=2.2,zorder=2)
aq.scatter(84,37.6,s=28,c='#e07832',zorder=4)
aq.annotate('Observed peak 37.6 cfs',xy=(84,37.6),xytext=(45,38.65),fontsize=10,color='#8f4b24',arrowprops=dict(arrowstyle='-',color='#b56d3a'),ha='left')
aq.set_ylabel('Discharge (cfs)',fontsize=11);aq.set_title('Observed discharge  |  USGS 10265150',loc='left',fontsize=12,weight='bold',color='#152e43',pad=10)
aq.grid(axis='y',color='#e0e5e8');aq.set_ylim(24,40);aq.set_xlim(0,96)
aq.set_xticks([0,7,31,55,79,96],['Jan 1\n17:00','Jan 2\n00:00','Jan 3','Jan 4','Jan 5','Jan 5\n17:00'])
aq.set_xlabel('Time (UTC)',fontsize=10)
vl=[a.axvline(0,color='#e07832',linewidth=1.6,zorder=5) for a in [ap,aq]]
fig.text(.50,.075,'STORM  93.8 mm  |  RUNOFF RATIO  0.0184%  |  EFFECTIVE P  0.0172 mm',fontsize=10,weight='bold',color='#152e43')
fig.text(.50,.045,'Constant 2 m/s • longest flow path 40.68 km • maximum channel travel time 5.65 h',fontsize=9,color='#455462')
fig.text(.055,.025,'Conceptual length-weighted routing; not a calibrated discharge simulation. Sources: USGS, NOAA, ArcGIS DEM-derived network.',fontsize=9,color='#455462')
start=pd.Timestamp(event.plot_start)
def update(i):
 vals=norm[:,i]; rgba=cmap(vals); rgba[vals<1e-5]=colors.to_rgba('#a4b5bc'); lc.set_color(rgba)
 for v in vl:v.set_xdata([t[i],t[i]])
 ts=start+pd.Timedelta(hours=float(t[i]));stamp.set_text(ts.strftime('%b %d, %Y  %H:%M UTC'))
 active=int(np.sum(vals>=1e-5)); stat.set_text(f'{active:,} / {len(g):,} reaches active   •   {t[i]:.1f} h elapsed')
update(70);fig.savefig('outputs/Hot_Creek_Storm_Pulse_Preview.png',dpi=100,facecolor=fig.get_facecolor())
writer=FFMpegWriter(fps=8,codec='libx264',bitrate=4200,extra_args=['-pix_fmt','yuv420p'])
with writer.saving(fig,'outputs/Hot_Creek_Storm_Pulse.mp4',dpi=90):
 for j,i in enumerate(frames):
  update(i);writer.grab_frame()
  if j%32==0: print(f'rendered {j+1}/{len(frames)}',flush=True)
plt.close(fig)
print('outlet peak',t[np.argmax(outlet_signal)],outlet_signal.max())
