"""Single-coordinate dilation trial family at fixed global charge."""
from stationary import np, solve
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar, brentq
from scipy.integrate import quad
import csv

def sweep(q,h):
    f,w,_=solve(.1,h,q)
    r=(np.arange(len(f))[:,None]+.5)*h
    z=(np.arange(f.shape[1])-f.shape[1]//2)*h
    fr,fz=np.gradient(f,h)
    dv=2*np.pi*r*h*h
    s=f*f
    mass=np.sum(dv*(1.5*f+r*fr+z*fz)**2)
    grad=fr**2+fz**2+s/r**2
    def energy(a):
        u=s/a**3
        return .5*q*w+np.sum(dv*(s*(.5-.3*u+.35*u*u/6)+.5*grad/a**2/(1+.1*u)))
    x=np.linspace(.7,1.6,901)
    V=CubicSpline(x,[energy(a) for a in x])
    a0=minimize_scalar(V,bounds=(.9,1.1),method='bounded').x
    freq=np.sqrt(V(a0,2)/mass)
    for k in range(1,41):
        outer=a0*(1+k/200)
        E=V(outer)
        inner=brentq(lambda a: V(a)-E,.7,a0)
        assert np.all(V(np.linspace(a0+.0001,outer,50),1)>0)
        J=quad(lambda a: np.sqrt(max(0,2*mass*(E-V(a)))),inner,outer)[0]/np.pi
        yield h,q,w,k/2,inner,outer,E-V(a0),freq,J

if __name__=='__main__':
    with open('action.csv','w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow('grid,charge,phase_rate,stretch_pct,inner,outer,excess_energy,linear_rate,action'.split(','))
        for h in (.25,.125):
            for q in (900,1200,1500):
                rows=list(sweep(q,h))
                print(rows[0],rows[-1],flush=True)
                writer.writerows(rows)
