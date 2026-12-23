"""Free 1D complex field with a rotating seed, no satellite seeds or periodic drive."""
import numpy as np
from scipy.signal import find_peaks
import csv

def run(h,seed):
    dt=h/5
    x=np.arange(-80,80,h)
    rng=np.random.default_rng(seed)
    T=np.repeat([0,.1,.5],6)[:,None]
    w=np.tile([.7,.8,.9],6)[:,None]
    amp=np.tile(np.repeat([.02,.15],3),3)[:,None]
    a=1-w*w
    # Analytic T=0 solution, used as initial data in every model.
    f=np.sqrt(a/(.3+np.sqrt(.09-.35*a/3)*np.cosh(2*np.sqrt(a)*x)))
    noise=np.zeros_like(f,dtype=complex)
    for k in range(1,17):
        noise+=(rng.normal(size=(6,1))+1j*rng.normal(size=(6,1))).repeat(1,axis=0)[np.arange(18)%6]*np.cos(k*x/4)/4
        noise+=(rng.normal(size=(6,1))+1j*rng.normal(size=(6,1)))[np.arange(18)%6]*np.sin(k*x/4)/4
    q=f+amp*noise*np.exp(-(x/28)**2)
    v=1j*w*f
    drag=np.exp(-dt*np.clip((abs(x)-60)/20,0,1)**2)
    def force(q):
        s=abs(q)**2
        y=q*(-1+1.2*s-.35*s*s)
        diff=np.diff(q)
        g=1/(1+.5*T*(s[:,1:]+s[:,:-1]))
        extra=.5*T*g*abs(diff)**2
        y[:,:-1]+=g*(diff+extra*q[:,:-1])/h**2
        y[:,1:]+=g*(-diff+extra*q[:,1:])/h**2
        return y
    v-=.5*dt*force(q)
    for j in range(round(320/dt)+1):
        if j%round(2/dt)==0:
            assert np.isfinite(q).all()
            for i,line in enumerate(q):
                rho=abs(line)**2
                ix=find_peaks(rho,prominence=.15,distance=round(4/h),height=.25)[0]
                ix=ix[abs(x[ix])<48]
                peak=ix[np.argmax(rho[ix])] if len(ix) else np.argmax(rho)
                yield [h,seed,T[i,0],w[i,0],amp[i,0],j*dt,len(ix),x[peak],rho[peak],np.angle(line[peak])]
        v=(v+dt*force(q))*drag
        q+=dt*v

if __name__=='__main__':
    with open('field.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow('h,seed,T,omega,noise,t,peaks,x,density,phase'.split(','))
        for h,seed in [(.25,23),(.25,57),(.125,23)]:
            out.writerows(run(h,seed))
            f.flush()
