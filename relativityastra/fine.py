from rings import solve,csv
with open('fine.csv','w',newline='') as out:
    writer=csv.writer(out)
    writer.writerow('model,T,h,omega,E,nu1,nu2,growth'.split(','))
    for T in (0,.035,.0375,.04,.045,.0475,.05,.1):
        for model,B in ([('plain',0)] if T==0 else [('space',0),('both',T)]):
            f,w,E,p=solve(T,B,.15)
            writer.writerow([model,T,.15,w,E,*sorted(p.real),max(abs(p.imag))])
            print(model,T,p,flush=True)
