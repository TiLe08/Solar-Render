"""Transform published slope-break and seismic profile picks into a local metric frame."""
import json, math
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
data=json.loads((ROOT/'survey.json').read_text())
def linear(x,t):
    (a,c),(b,d)=t
    return c+(x-a)*(d-c)/(b-a)
def georef(i,j):
    tie=data['panel_a_ties']
    return np.array([linear(i,tie['east']),linear(j,tie['north'])])
origin=georef(*data['origin_xy'])
S,C=math.sin(math.radians(data['flow_deg'])),math.cos(math.radians(data['flow_deg']))
# Positive u goes downstream, positive v points to the right bank.
matrix=np.array([[S,C],[C,-S]])
scale=np.array([89270,110990])
def geo(u,v):
    return origin+(matrix@[u,v])/scale
def load():
    i,j=np.array(data['break_xy']).T
    rim=(matrix@((georef(i,j).T-origin)*scale).T).T
    x,y=np.array(data['twt_xy']).T
    px,m=data['scale_px_m']
    distance=(x-data['crest_x'])*m/px
    depth=linear(y,data['time_ties'])*data['water_speed_m_s']/2
    return rim,np.column_stack([distance,depth])
rim,profile=load()
if __name__=='__main__':
    print(origin,rim,profile)
