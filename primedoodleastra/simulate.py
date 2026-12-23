"""Focusing lattice waves. No arithmetic labels enter the evolution."""
import numpy as np
import csv
from itertools import combinations_with_replacement
pairs=list(combinations_with_replacement(range(1,13),2))
G=.095
N=32
def run(seed,dt,size=N,modes=pairs):
    rng=np.random.default_rng(seed)
    x,y=np.indices((size,size))*2*np.pi/size
    noise=rng.normal(size=(N,N))
    noise=(noise+noise.T)/2
    if size!=N:
        from scipy.signal import resample
        noise=resample(resample(noise,size,axis=0),size,axis=1)
    noise=(noise-noise.mean())/noise.std()
    u=np.array([np.exp(1j*(m*x+n*y)) for m,n in modes])*(1+.003*noise)
    phase=np.exp(-1j*dt*(size/N)**2*(4-2*np.cos(x)-2*np.cos(y)))
    traces=[]
    for j in range(round(80/dt)+1):
        if j%round(1/dt)==0:
            rho=abs(u)**2
            assert np.max(abs(rho.mean((1,2))-1.000009))<1e-9
            traces.append(rho.std((1,2))/rho.mean((1,2)))
        if j==round(80/dt): break
        u*=np.exp(.5j*dt*G*abs(u)**2)
        u=np.fft.ifft2(phase*np.fft.fft2(u))
        u*=np.exp(.5j*dt*G*abs(u)**2)
    return np.array(traces).T
if __name__=='__main__':
    with open('traces.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['seed','dt','m','n']+list(range(81)))
        for seed,dt in [(17,.2),(71,.2),(17,.1)]:
            for pair,trace in zip(pairs,run(seed,dt)):
                out.writerow([seed,dt,*pair,*trace])
            f.flush()
