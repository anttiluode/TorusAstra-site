"""Fixed-Q cylindrical profile for the TorusAstra gradient energy."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
from scipy.ndimage import map_coordinates

def objective(flat,r,h,T,Q):
    f=flat.reshape(len(r),-1)
    s=f*f
    jac=2*np.pi*r[:,None]
    dv=jac*h*h
    N=(dv*s).sum()
    g=1/(1+T*s)
    E=.5*Q**2/N+np.sum(dv*s*(.5-.3*s+.35/6*s*s+.5*g/r[:,None]**2))
    grad=dv*f*(1-1.2*s+.35*s*s+g*g/r[:,None]**2-(Q/N)**2)
    for axis in (0,1):
        a,b=(slice(None,-1),slice(1,None)) if axis==0 else ((slice(None),slice(None,-1)),(slice(None),slice(1,None)))
        weight=jac[:-1]+np.pi*h if axis==0 else jac
        delta=f[b]-f[a]
        link=1/(1+.5*T*(s[a]+s[b]))
        E+=.5*np.sum(weight*link*delta**2)
        grad[a]-=weight*link*(delta+.5*T*link*f[a]*delta**2)
        grad[b]+=weight*link*(delta-.5*T*link*f[b]*delta**2)
    return E,grad.ravel()

def solve(T,h=.25,Q=1200):
    r=(np.arange(round(18/h))+.5)*h
    z=np.arange(-round(14/h),round(14/h)+1)*h
    guess=1.6*np.tanh(r[:,None])*np.exp(-((r[:,None]-4.4)**2+z**2)/10)
    res=minimize(objective,guess.ravel(),args=(r,h,T,Q),jac=True,method='L-BFGS-B',
        options=dict(ftol=1e-14,gtol=1e-8,maxiter=3000,maxcor=14))
    if not res.success: raise ValueError(res.message)
    f=res.x.reshape(guess.shape)
    w=Q/(2*np.pi*h*h*np.sum(r[:,None]*f*f))
    return f,w,h


