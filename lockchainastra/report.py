import numpy as np
import csv
a=np.loadtxt('field.csv',delimiter=',',skiprows=1).reshape(3,161,18,10).transpose(0,2,1,3).reshape(-1,161,10)
assert np.all(a[:,:,:5]==a[:,0:1,:5])
print('max simultaneous peaks',a[:,:,6].max(),'late',a[:,80:,6].max(),'with one throughout late',(a[:,80:,6]==1).all(1).sum())
with open('field_summary.csv','w',newline='') as f:
    out=csv.writer(f)
    out.writerow('h,seed,T,omega,noise,max_peaks,late_max,late_min,final_x,final_density'.split(','))
    for b in a:
        out.writerow([*b[0,:5],b[:,6].max(),b[80:,6].max(),b[80:,6].min(),*b[-1,7:9]])
for seed in [11,37]:
    rows=[r for r in csv.DictReader(open('counts.csv')) if int(r['seed'])==seed and r['K']=='0.95' and int(r['N'])<=12]
    n=np.arange(2,13)
    for target,feature in [('direct','H'),('direct_mean_window','Omega')]:
        y=np.array([float(r[target]) for r in rows])
        if target=='direct':y=np.log(y)
        for extra in [False,True]:
            X=np.array([np.ones(len(n)),np.log(n)]+([np.array([float(r[feature]) for r in rows])] if extra else [])).T
            pred=[X[i]@np.linalg.lstsq(X[n!=k],y[n!=k],rcond=None)[0] for i,k in enumerate(n)]
            print(seed,target,extra,np.mean(abs(y-pred)))
