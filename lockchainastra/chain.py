"""Two directed circle maps. No target ratios or prime labels in updates."""
import numpy as np
import csv
from math import isqrt
from collections import Counter

def simulate(seed,K,count=16000):
    rng=np.random.default_rng(seed)
    rates=rng.uniform(.06,.68,(2,count))
    x=rng.random(rates.shape)
    def step():
        nonlocal x
        x=x+rates-K/(2*np.pi)*np.sin(2*np.pi*x)
    for _ in range(256): step()
    history=[x.copy()]
    for _ in range(128):
        step()
        history.append(x.copy())
    n=np.rint(128/np.maximum(x-history[0],1)).astype(int)
    valid=(n>=2)&(n<=12)
    # A translated recurrence x(t+n)=x(t)+1 excludes slow phase slips.
    history=np.array(history)
    for j in range(117):
        k=np.arange(count)
        future=np.asarray(history[j+2:j+13])
        delta=future[np.clip(n-2,0,10),np.arange(2)[:,None],k]-history[j]-1
        valid&=abs(delta)<.002
    # Disturb each link by a small phase jump and measure loss of phase memory.
    x=x+rng.uniform(-.015,.015,x.shape)
    start=x.copy()
    lost=np.full(x.shape,513)
    for t in range(1,513):
        step()
        miss=(t%n==0)&(abs(x-start-t/n)>.05)
        lost[(lost==513)&miss]=t
    return np.where(valid,n,0),lost

def H(n):
    if n==1: return 1
    return sum(H(n//k) for k in range(2,n+1) if n%k==0)
def omega(n):
    for k in range(2,isqrt(n)+1):
        if n%k==0: return 1+omega(n//k)
    return int(n>1)
if __name__=='__main__':
    with open('counts.csv','w',newline='') as f,open('routes.csv','w',newline='') as routes:
        out=csv.writer(f); paths=csv.writer(routes)
        out.writerow('seed,K,N,prime,H,Omega,direct,chain,expected,retained,direct_retained,direct_mean_window'.split(','))
        paths.writerow('seed,K,first,second,count,retained'.split(','))
        for seed in [11,37]:
            for K in [0,.65,.95]:
                (a,b),lost=simulate(seed,K)
                survive=(lost>512).all(axis=0)
                c=Counter(zip(a,b))
                for (i,j),v in sorted(c.items()):
                    paths.writerow([seed,K,i,j,v,((a==i)&(b==j)&survive).sum() if i*j else 0])
                for n in range(2,145):
                    expected=sum((a==i).sum()*(b==n//i).sum()/len(a) for i in range(2,13) if n%i==0 and 2<=n//i<=12)
                    out.writerow([seed,K,n,int(omega(n)==1),H(n),omega(n),(a==n).sum(),(a*b==n).sum(),expected,((a*b==n)&survive).sum(),((a==n)&(lost[0]>512)).sum(),min(512,np.minimum(lost[0,a==n],512).mean()) if (a==n).any() else ""])
                print(seed,K,(a>0).sum(),(a*b>0).sum(),((a*b>0)&survive).sum(),flush=True)
