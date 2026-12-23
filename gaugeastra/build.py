import csv,json
from pathlib import Path
import numpy as np
rows=list(csv.DictReader(Path('tracks.csv').open()))
assert len(rows)==2415
assert max(abs(float(r['norm'])-1) for r in rows)<1e-8
data={}
for name in dict.fromkeys(r['case'] for r in rows):
    a=np.array([[float(r[key]) for key in ('inside8','mean_radius')] for r in rows if r['case']==name]).reshape(3,161,2)
    print(name,a[1,-1],abs(a[1]-a[0]).max(axis=0),abs(a[2]-a[0]).max(axis=0))
    assert abs(a[1,:,0]-a[0,:,0]).max()<.01
    assert abs(a[2,:,0]-a[0,:,0]).max()<.001
    data[name]=a[1].round(7).tolist()
assert np.isclose(data['free'][-1][1],8/np.sqrt(np.pi)*np.sqrt(26),rtol=1e-5)
Path('index.html').write_text(Path('viewer.template').read_text(encoding='utf8').replace('DATA_HERE',json.dumps(data)),encoding='utf8')
