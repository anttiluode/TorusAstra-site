"""Periodic 1D focusing wave and a real, dynamical clock field."""
import numpy as np
import csv

cases=['right','left','node','empty','free clock','travel','uniform','shifted','kick','free kick','bare kick']
def run(n,dt):
    L=128 if n==1024 else 64
    x=np.arange(n)*L/n-L/2
    k=2*np.pi*np.fft.fftfreq(n,L/n)
    K=np.pi/8
    omega=np.sqrt(4+k*k)
    c=np.cos(dt*omega)
    s=np.sin(dt*omega)
    kinetic=np.exp(-.5j*dt*k*k)
    origin=np.zeros((len(cases),1))
    origin[7]=.37
    target=np.array([2,-2,0,2,2,2,2,2,0,0,0])[:,None]
    X=x-origin
    u=1/np.cosh(X)*np.exp(1j*.10*X*(np.arange(len(cases))[:,None]>=8))
    b=np.sin(K*(X-target))
    b[[3,10]]=0
    b[6]=1
    v=np.zeros_like(b)
    v[5]=-np.hypot(2,K)*np.cos(K*(X[5]-2))
    g=.08
    back=np.ones_like(origin)
    back[[4,9]]=0
    def kick():
        u[:]*=np.exp(.5j*dt*(abs(u)**2-g*b*b))
        v[:]-=dt*g*back*b*abs(u)**2
    for i in range(round(160/dt)+1):
        if i%round(.25/dt)==0:
            rho=abs(u)**2
            def dx(f):
                return np.fft.ifft(1j*k*np.fft.fft(f))
            energy=(.5*abs(dx(u))**2-.5*rho**2+g*b*b*rho+.5*(v*v+abs(dx(b))**2+4*b*b)).mean(axis=1)*L
            center=(rho*X).sum(axis=1)/rho.sum(axis=1)
            for j,name in enumerate(cases):
                yield n,dt,name,i*dt,center[j],rho[j].mean()*L,energy[j],np.sqrt(np.mean((b[j]-b[4])**2)) if j==0 else ''
        if i==round(160/dt): break
        kick()
        u=np.fft.ifft(kinetic*np.fft.fft(u))
        B,V=np.fft.fft(b),np.fft.fft(v)
        b=np.fft.ifft(c*B+s/omega*V).real
        v=np.fft.ifft(c*V-omega*s*B).real
        kick()

if __name__=='__main__':
    with open('tracks.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow('cells,dt,case,time,center,norm,energy,clock_rms_vs_free'.split(','))
        for n,dt in [(256,.025),(512,.0125),(512,.01),(1024,.0125)]:
            w.writerows(run(n,dt))

