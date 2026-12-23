"""Radial wave packet, longitudinal Maxwell field and a retarded neutral scalar."""
import csv
import numpy as np
from scipy.fft import dst

cases=['free','electric','balanced','stronger','scalar']
def run(L,h,dt):
    r=np.arange(1,round(L/h))*h
    k=np.arange(1,len(r)+1)*np.pi/L
    e=np.array([0,1,1,1,0])[:,None]
    g=np.array([0,0,1,1.3,1.3])[:,None]
    u=r*np.exp(-.5*(r/4)**2)
    u=u/np.sqrt(h*np.sum(u*u))*np.ones_like(g)
    w=np.zeros_like(u)
    u=u.astype(complex)
    v=w.copy()
    phase=np.exp(-.5j*k*k*dt)
    c=np.cos(k*dt)
    s=np.sin(k*dt)
    def transform(a):
        return dst(a,type=1,norm='ortho')
    def kick():
        rho=abs(u)**2*h
        # Coulomb kernel 1/max(r,r') from spherical Gauss law.
        potential=np.cumsum(rho,axis=1)/r+np.cumsum((rho/r)[:,::-1],axis=1)[:,::-1]-rho/r
        u[:]*=np.exp(-.5j*dt*(e**2*potential-g*w/r))
        v[:]+=.5*dt*g*rho/(h*r)
    stride=round(.5/dt)
    for i in range(round(80/dt)+1):
        if i%stride==0:
            rho=abs(u)**2*h
            for j,name in enumerate(cases):
                yield L,h,dt,name,i*dt,np.sum(rho[j]*r),np.sum(rho[j,r<8])+.5*np.sum(rho[j,r==8]),rho[j].sum(),np.sum(rho[j,r>L-12])
        if i==round(80/dt): break
        kick()
        u=transform(transform(u)*phase)
        W,V=transform(w),transform(v)
        w=transform(c*W+s/k*V)
        v=transform(c*V-k*s*W)
        kick()

if __name__=='__main__':
    with open('tracks.csv','w',newline='') as file:
        out=csv.writer(file)
        out.writerow('box,h,dt,case,time,mean_radius,inside8,norm,edge'.split(','))
        for config in [(128,.25,.05),(128,.125,.025),(192,.25,.05)]:
            out.writerows(run(*config))

