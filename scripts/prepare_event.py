import pandas as pd
from pathlib import Path
out=Path('data')
events=pd.read_csv('work/top5_precipitation_events.csv'); e=events.loc[events.event_id==265].iloc[0]
event=events.loc[events.event_id==265]; event.to_csv(out/'event_metrics.csv',index=False)
p=pd.read_csv('work/precipitation_hourly_2008_2024.csv'); p=p.loc[(p.hour>=e.plot_start)&(p.hour<=e.plot_end)].copy()
p['relative_hour']=(pd.to_datetime(p.hour)-pd.Timestamp(e.plot_start)).dt.total_seconds()/3600
p['selected_storm']=p.hour.between(e.precip_start,e.precip_end)
p['selected_storm_precip_mm']=p.precip_mm.where(p.selected_storm,0)
p['effective_precip_mm']=p.selected_storm_precip_mm*e.runoff_ratio
p.to_csv(out/'event_precipitation_hourly.csv',index=False)
q=pd.read_csv('work/all_event_discharge_curves.csv'); q=q.loc[q.event_id==265].copy()
q['relative_hour']=(pd.to_datetime(q.time)-pd.Timestamp(e.plot_start)).dt.total_seconds()/3600
q.to_csv(out/'event_discharge_15min.csv',index=False)
print('event depth',p.selected_storm_precip_mm.sum(),'eff depth',p.effective_precip_mm.sum(),'other precip',p.loc[~p.selected_storm,'precip_mm'].sum())
