from simulate import run,csv
cases=[(1,2),(2,3),(8,8),(10,11),(12,12)]
with open('refinement.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['size','m','n','first_crossing']+list(range(81)))
    for size in [32,64,128]:
        for pair,t in zip(cases,run(17,.1,size,cases)):
            hit=next((i for i,x in enumerate(t) if x>=.1),None)
            print(size,pair,hit,flush=True)
            w.writerow([size,*pair,hit,*t])
