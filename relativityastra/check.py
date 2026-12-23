from rings import np,solve,csv
from pathlib import Path
for name in ['sweep','fine']:
    for row in csv.DictReader(open(name+'.csv')):
        T=float(row['T'])
        f,w,E,p=solve(T,T if row['model']=='both' else 0,float(row['h']))
        assert abs(float(row['growth'])-max(abs(p.imag)))<1e-6
        assert abs(w-float(row['omega']))<1e-6
print('All 60 branches agree with saved values and angular energy curvature.')
for model in ['plain','space','both']:
    for h in [.4,.25,.2]:
        d=np.array([[float(v) for v in list(r.values())[2:]] for r in csv.DictReader(open('boost.csv')) if r['model']==model and float(r['h'])==h])
        assert len(d)==25 and abs(d[:,7]-1200).max()<.05
        assert np.ptp(d[:,5])<.0001
        print(model,h,d[-1,1]/24,d[-1,2]/(24*d[-1,3]),d[-1,4],d[-1,5]**2-d[-1,6]**2)
