"""Add labels after evolution and compare held-out shells."""
from simulate import N,G,pairs,np,csv
from math import gcd,isqrt
from pathlib import Path
import json

def channels(m,n):
    # p + q = k, p dot q = 0. Both norms at most |k|.
    r=isqrt(m*m+n*n)
    return sum(i*(m-i)+j*(n-j)==0 and (i,j)<(m-i,n-j) and
               (i,j)!=(0,0) and (i,j)!=(m,n)
               for i in range(-r,r+1) for j in range(-r,r+1))

def fastest(m,n,size):
    a=2*np.pi/size
    d=2*(1-np.cos(a*np.arange(size)))*(size/N)**2
    v=d[:,None]*np.cos(m*a)+d*np.cos(n*a)
    return float(np.sqrt(max(0,(v*(2*G-v)).max())))

rows=list(csv.DictReader(open('traces.csv')))
assert len(rows)==3*len(pairs)
data=[]
for m,n in pairs:
    t=np.array([[float(r[str(j)]) for j in range(81)] for r in rows if int(r['m'])==m and int(r['n'])==n])
    k=m*m+n*n
    prime=int(all(k%i for i in range(2,isqrt(k)+1)))
    rates=np.polyfit(np.arange(10,36),np.log(t[:,10:36]).T,1)[0]
    hit=[next((i for i,z in enumerate(a) if z>=.1),None) for a in t]
    data.append(dict(m=m,n=n,shell=k,prime=prime,loops=gcd(m,n),channels=channels(m,n),
        linear=fastest(m,n,32),fine=fastest(m,n,128),rate=rates[0],repeat=rates[1],
        halfstep=rates[2],time=hit[0],second=hit[1],check=hit[2]))
assert all(r['loops']==1 for r in data if r['prime'])
assert next(r for r in data if r['shell']==5)['channels']==1
with open('map.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=data[0].keys())
    w.writeheader()
    w.writerows(data)
def col(key): return np.array([r[key] for r in data])
shell=col('shell')
print('pairs, primes, crossings',len(data),sum(col('prime')),sum(r['time'] is not None for r in data))
print('step diff',abs(col('rate')-col('halfstep')).max(),'range',col('rate').min(),col('rate').max())
print('fine',col('fine').min(),col('fine').max())
for key in ('rate','repeat'):
    for extra in (False,True):
        X=np.array([np.ones(len(data)),shell,col('n')-col('m'),col('loops'),col('linear')]+([col('prime')] if extra else [])).T
        y=col(key)
        pred=[]
        for i,k in enumerate(shell):
            mask=shell!=k
            pred.append(X[i]@np.linalg.lstsq(X[mask],y[mask],rcond=None)[0])
        print(key,extra,'MAE',abs(y-pred).mean())
if Path('viewer.template').exists():
    Path('index.html').write_text(Path('viewer.template').read_text(encoding='utf8').replace('DATA_HERE',json.dumps(data)),encoding='utf8')
