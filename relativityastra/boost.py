"""Axisymmetric boosted initial data, with winding one and no incoming drive."""
from rings import np,solve,csv
from scipy.ndimage import map_coordinates

def run(T,B,h,speed=.45):
    f,w,E0,_=solve(T,B,h)
    r=(np.arange(len(f))+.5)[:,None]*h
    z=np.arange(-round(32/h),round(32/h)+1)*h
    vol=2*np.pi*r*h*h
    gamma=(1-speed**2)**-.5
    F=np.pad(np.hstack((f[:,1:][:,::-1],f)),((0,0),(6,6)),mode='edge')
    F[:,:6]=0
    F[:,-6:]=0
    def shape(Z):
        return map_coordinates(F,np.broadcast_arrays(np.arange(len(f))[:,None],Z/h+F.shape[1]//2),order=3)
    def state(u):
        return shape(u)*np.exp(-1j*w*speed*u)
    def width(d,x):
        return np.sqrt((d*x*x).sum()/d.sum())
    rest=shape(z)
    width0=width(vol*rest**2,z)
    q=state(gamma*z)
    v=gamma*(1j*w*q-speed*(shape(gamma*z+.001)-shape(gamma*z-.001))/.002*np.exp(-1j*w*speed*gamma*z))
    def acc(q,v):
        s=abs(q)**2
        g=1/(1+T*s)
        b=1/(1+B*s)
        a=-(1-1.2*s+.35*s*s+g*g/r**2)*q
        for left,right,wl,wr in [(np.s_[:-1,:],np.s_[1:,:],1+h/(2*r[:-1]),1-h/(2*r[1:])),
                                 (np.s_[:,:-1],np.s_[:,1:],1,1)]:
            link=1/(1+.5*T*(s[left]+s[right]))
            d=q[right]-q[left]
            extra=.5*T*link*abs(d)**2
            a[left]+=wl*link*(d+extra*q[left])/h**2
            a[right]+=wr*link*(-d+extra*q[right])/h**2
        return a/b+B*b*np.conj(q)*v*v
    dt=h/4
    for j in range(round(24/dt)+1):
        if j%round(1/dt)==0:
            s=abs(q)**2
            b=1/(1+B*s)
            charge=vol*b*(q.conj()*v).imag
            center=(charge*z).sum()/charge.sum()
            dz=np.gradient(q,h,axis=1)
            P=-np.sum(vol*b*(dz.conj()*v).real)
            E=vol*(.5*b*abs(v)**2+s*(.5-.3*s+.35*s*s/6+.5/(1+T*s)/r**2))
            for axis in (0,1):
                left,right=(np.s_[:-1,:],np.s_[1:,:]) if axis==0 else (np.s_[:,:-1],np.s_[:,1:])
                weight=(vol[:-1]+vol[1:])/2 if axis==0 else vol
                link=.5*weight*abs(q[right]-q[left])**2/h**2/(1+.5*T*(s[left]+s[right]))
                E[left]+=.5*link
                E[right]+=.5*link
            phase=np.angle(np.sum(vol*q*state(gamma*(z-center)).conj()))
            yield [j*dt,center,phase,w,width(vol*s,z-center)/width0,E.sum()/E0,P/E0,charge.sum(),E[:,abs(z-center)>9].sum()/E.sum()]
        if j==round(24/dt):break
        a=acc(q,v)
        v2=v+.5*dt*a
        a2=acc(q+.5*dt*v,v2)
        v3=v+.5*dt*a2
        a3=acc(q+.5*dt*v2,v3)
        v4=v+dt*a3
        a4=acc(q+dt*v3,v4)
        q=q+dt/6*(v+2*v2+2*v3+v4)
        v=v+dt/6*(a+2*a2+2*a3+a4)

if __name__=='__main__':
    with open('boost.csv','w',newline='') as file:
        writer=csv.writer(file)
        writer.writerow('model,h,t,center,phase,omega,width_ratio,E_over_E0,P_over_E0,Q,outer_energy_fraction'.split(','))
        for h in [.4,.25,.2]:
            for model,T,B in [('plain',0,0),('space',.1,0),('both',.1,.1)]:
                d=np.array(list(run(T,B,h)))
                d[:,2]=np.unwrap(d[:,2])
                assert np.isfinite(d).all()
                writer.writerows([[model,h,*row] for row in d])
                file.flush()
                print(model,h,d[-1],flush=True)
