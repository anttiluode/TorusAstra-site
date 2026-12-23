import csv,numpy as np
rows=list(csv.DictReader(open('tracks.csv')))
def trace(name,n=512,dt=.01,col='center'):
    return np.array([float(r[col]) for r in rows if r['case']==name and int(r['cells'])==n and float(r['dt'])==dt])
for name in dict.fromkeys(r['case'] for r in rows):
    a=trace(name)
    print(name,*np.round([a.min(),a.max(),a[-1],abs(a-trace(name,256,.025)).max(),np.ptp(trace(name,col='energy'))],7))
print('shift',abs(trace('right')-trace('shifted')).max())
import matplotlib.pyplot as plt
t=trace('right',col='time')
fig,axes=plt.subplots(3,1,figsize=(10,9),sharex=True,layout='constrained')
fig.patch.set_facecolor('#081724')
for ax in axes:
    ax.set_facecolor('#081724')
    ax.tick_params(colors='#c0d0df')
    ax.spines[:].set_visible(False)
    ax.grid(alpha=.14)
    ax.set_xlim(0,160)
def panel(ax,title,names):
    ax.set_title(title,color='white',loc='left',size=14,pad=12)
    for (name,label),color in zip(names,['#5be7ce','#ffbd72','#ac99ff']):
        ax.plot(t,trace(name),label=label,color=color,lw=2)
    ax.legend(loc='upper left',bbox_to_anchor=(0,1.02),ncol=3,frameon=False,labelcolor='white')
    ax.margins(y=.25)
    ax.set_ylabel('Packet center',color='white')
panel(axes[0],'Move the node and the packet follows',[('right','Node at +2'),('left','Node at −2'),('uniform','Uniform clock')])
panel(axes[1],'Give the packet the same initial speed',[('kick','Standing clock'),('bare kick','No clock')])
panel(axes[2],'Keep the standing wave and switch off feedback',[('right','Two-way'),('free clock','One-way')])
axes[2].lines[1].set_linestyle('--')
axes[2].set_xlabel('Simulation time',color='white')
fig.savefig('clockgrid.png',dpi=150)
for name in ['kick','right','bare kick']:
    a=trace(name,1024,.0125)
    print('wide',name,a.min(),a.max(),abs(a-trace(name,512,.0125)).max())
    assert len(a)==641
assert abs(trace('bare kick')[-1]-16)<.001
assert abs(trace('right')+trace('left')).max()<.001
assert abs(trace('kick')).max()<1.1
import json
tracks={name:trace(name).round(6).tolist() for name in dict.fromkeys(r['case'] for r in rows)}
from pathlib import Path
Path('index.html').write_text(Path('viewer.template').read_text(encoding='utf8').replace('TRACKS_HERE',json.dumps(tracks)),encoding='utf8')
