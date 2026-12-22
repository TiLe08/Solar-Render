"""Export the hand-traced survey controls with geographic and depth units."""
import csv
import json
from pathlib import Path
if __package__:
    from .drive import config
    from .survey import data, geo, rim, profile, origin
else:
    from drive import config
    from survey import data, geo, rim, profile, origin


def feature(kind,positions,name,role):
    return {'type':'Feature','properties':{'name':name,'role':role,
            'source':data['doi'],'registration':'modern lon/lat, uncertainty at least hundreds of m'},
            'geometry':{'type':kind,'coordinates':positions}}


def plan():
    e=config(3840,7)
    return dict(type='FeatureCollection',features=[
        feature('LineString',[geo(*p).round(6).tolist() for p in rim],
                'Canyon slope break','Approximate Fig. 4a picks'),
        feature('Point',origin.round(6).tolist(),'Flow frame origin','Registration choice'),
        feature('Point',[round(t,6) for t in e['lon_lat_deg']],'North rim eye','Reconstruction choice')])


def write(folder):
    (folder/'Noto.geojson').write_text(json.dumps(plan(),indent=2)+'\n')
    with (folder/'CIR-07.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['figure_x_px','figure_y_px','distance_from_break_m','two_way_time_s','modern_water_depth_m'])
        for (x,y),(distance,z) in zip(data['twt_xy'],profile):
            out.writerow([x,y,round(distance,1),round(z*2/data['water_speed_m_s'],4),round(z,1)])


if __name__=='__main__':
    write(Path.cwd())
