"""Fixed-charge rings and even m=2 rotating-frame sidebands."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import diags, bmat, coo_matrix, eye
from scipy.sparse.linalg import eigs
import csv

def solve(T,B,h,R=16,Z=12,Q=1200):
    r=(np.arange(round(R/h))+.5)*h
    z=np.arange(round(Z/h)+1)*h
    nr,nz=len(r),len(z)
    dv=4*np.pi*r[:,None]*h*h*np.ones_like(z)
    dv[:,0]*=.5
    scale=np.sqrt(dv)
    def energy(x,w=None):
        f=x.reshape(dv.shape)/scale
        s=f*f
        g=1/(1+T*s)
        b=1/(1+B*s)
        N=np.sum(dv*s*b)
        fixed=w is not None
        if not fixed: w=Q/N
        E=np.sum(dv*s*(.5-.3*s+.35/6*s*s+.5*g/r[:,None]**2))
        d=dv*f*(1-1.2*s+.35*s*s+g*g/r[:,None]**2-w*w*b*b)
        for axis in (0,1):
            a,c=(np.s_[:-1,:],np.s_[1:,:]) if axis==0 else (np.s_[:,:-1],np.s_[:,1:])
            weight=(dv[a]+dv[c])/(2*h*h) if axis==0 else dv[c]/h**2
            diff=f[c]-f[a]
            link=1/(1+.5*T*(s[a]+s[c]))
            E+=.5*np.sum(weight*link*diff**2)
            d[a]-=weight*link*(diff+.5*T*link*f[a]*diff**2)
            d[c]+=weight*link*(diff-.5*T*link*f[c]*diff**2)
        return E+(-.5*N*w*w if fixed else .5*Q*w),(d/scale).ravel()
    f0=1.6*np.tanh(r[:,None])*np.exp(-((r[:,None]-4.4)**2+z**2)/10)
    opt=minimize(energy,(f0*scale).ravel(),jac=True,method='L-BFGS-B',options=dict(ftol=1e-15,gtol=1e-10,maxiter=3000))
    assert opt.success and abs(opt.jac).max()<2e-5
    x=opt.x
    f=x.reshape(dv.shape)/scale
    s=f*f
    b=1/(1+B*s)
    g=1/(1+T*s)
    w=Q/np.sum(dv*s*b)
    # Amplitude Hessian at fixed omega, five-color stencil differentiation.
    i,j=np.indices(dv.shape)
    rows=[];cols=[];vals=[]
    for color in range(5):
        mask=(i+2*j)%5==color
        step=1e-5*mask.ravel()
        y=(energy(x+step,w)[1]-energy(x-step,w)[1])/2e-5
        a,c=np.where(mask)
        for dr,dz in [(0,0),(1,0),(-1,0),(0,1),(0,-1)]:
            p,q=a+dr,c+dz
            ok=(p>=0)&(p<nr)&(q>=0)&(q<nz)
            row=p[ok]*nz+q[ok]
            rows.extend(row);cols.extend((a*nz+c)[ok]);vals.extend(y[row])
    U=coo_matrix((vals,(rows,cols)),shape=(x.size,x.size)).tocsr()
    assert abs(U-U.T).max()<1e-6
    # Imaginary perturbation: the link density changes only at second order.
    local=1-1.2*s+.35*s*s+g*g/r[:,None]**2-w*w*b*b
    V=diags(local.ravel())
    ids=np.arange(x.size).reshape(f.shape)
    for axis in (0,1):
        a,c=(np.s_[:-1,:],np.s_[1:,:]) if axis==0 else (np.s_[:,:-1],np.s_[:,1:])
        weight=(dv[a]+dv[c])/(2*h*h) if axis==0 else dv[c]/h**2
        link=1/(1+.5*T*(s[a]+s[c]))
        off=-weight*link/(scale[a]*scale[c])
        diag=weight*link*(1-.5*T*link*(f[c]-f[a])**2)
        A,C=ids[a].ravel(),ids[c].ravel()
        V+=coo_matrix((np.concatenate([off.ravel(),off.ravel(),(diag/dv[a]).ravel(),(diag/dv[c]).ravel()]),
                       (np.r_[A,C,A,C],np.r_[C,A,A,C])),shape=U.shape)
    assert abs(V@x).max()<2e-5
    # Independent angular quadrature checks the two Hessians and the cross term.
    rng=np.random.default_rng(16)
    u=f*(1+.1*rng.normal(size=f.shape))
    v=f*(1+.1*rng.normal(size=f.shape))
    def angular_energy(t):
        theta=2*np.pi*np.arange(16)/16
        c=np.cos(2*theta); d=np.sin(2*theta)
        F=f[:,:,None]+t*(u[:,:,None]*c+1j*v[:,:,None]*d)
        A=1j*F+2*t*(-u[:,:,None]*d+1j*v[:,:,None]*c)
        y=abs(F)**2
        total=(dv[:,:,None]*(y*(.5-.3*y+.35/6*y*y-.5*w*w/(1+B*y))
                   +.5*abs(A)**2/(r[:,None,None]**2*(1+T*y)))).sum()
        for axis in (0,1):
            a,c=(np.s_[:-1,:],np.s_[1:,:]) if axis==0 else (np.s_[:,:-1],np.s_[:,1:])
            weight=(dv[a]+dv[c])/(2*h*h) if axis==0 else dv[c]/h**2
            total+=.5*(weight[:,:,None]*abs(F[a]-F[c])**2/(1+.5*T*(y[a]+y[c]))).sum()
        return total/16
    uv=(u*scale).ravel()
    vv=(v*scale).ravel()
    expected=.5*(uv@(U@uv)+vv@(V@vv)+np.sum(dv*(4*g*(u*u+v*v)+8*g*g*u*v)/r[:,None]**2))
    t=.0001
    measured=(angular_energy(t)+angular_energy(-t)-2*angular_energy(0))/t**2
    assert np.isclose(measured,expected,rtol=2e-6), (measured,expected)
    def D(y): return diags((y/b).ravel())
    m=2
    P=diags(1/b.ravel())
    angular=D(m*m*g/r[:,None]**2)
    cross=D(2*m*g*g/r[:,None]**2)
    W=D(-2*w*b*b)
    I=eye(x.size)
    M=bmat([[None,None,I,None],[None,None,None,I],
            [P@U+angular,cross,None,W],[cross,P@V+angular,W,None]],format='csc')
    values=eigs(M,k=4,sigma=.073,return_eigenvectors=False,v0=np.random.default_rng(42).normal(size=M.shape[0]))
    pair=values[np.argsort(abs(values-.073))[:2]]
    return f,w,opt.fun,pair

if __name__=='__main__':
    with open('sweep.csv','w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow('model,T,h,omega,E,nu1,nu2,growth'.split(','))
        for h in [.4,.25,.2]:
            for T in [0,.02,.032,.035,.0375,.04,.05,.1]:
                for model,B in ([('plain',0)] if T==0 else [('space',0),('both',T)]):
                    f,w,E,p=solve(T,B,h)
                    row=[model,T,h,w,E,*sorted(p.real),max(abs(p.imag))]
                    print(model,T,h,round(w,5),p,flush=True)
                    writer.writerow(row)
                    out.flush()
