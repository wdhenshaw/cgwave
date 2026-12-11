# Stability of the discrete interface conditions for random materials (run in this directory)
import numpy as np, interfaceStability as S
from scipy.optimize import root
rng=np.random.default_rng(1)
bad={4:[],5:[],6:[]}; n=0
for it in range(120):
    nd=2 if it%3 else 3
    kw=dict(N=int(rng.choice([10,20,30])) if nd==2 else 10,cfl=float(rng.choice([1.,.9,.5,.1,.01])),
     rho=(1.,float(10**rng.uniform(-2,2))),kappa=(1.,float(10**rng.uniform(-2,2))),
     d=tuple(float(x) for x in rng.choice([0,1,10,100,500],2)),nd=nd)
    p=S.P(**kw); bm=float(rng.choice([0,0,20,200])); p.beta=(0.,bm) if rng.random()<.5 else (bm,0.)
    p.dt/=np.sqrt(1+bm*p.dt**2/4); p.D=[1+p.d[k]*p.dt/2 for k in (0,1)]
    n+=1
    for q in bad:
        r,t,g=S.worst(p,'disc',{'ext':q},7)
        if r-1>1e-7: bad[q].append((r-1,kw,p.beta,t))
print('cases',n)
for q in bad:
    print('ext',q,'unstable',len(bad[q]))
    for b in sorted(bad[q],key=lambda b:-b[0])[:5]: print('   ',b)
# finer grids + ext 5
for N in (40,80):
    for c in (.9,.1):
        print('N',N,'cfl',c,[ '%.1e'%(S.worst(S.P(N=N,cfl=c,d=(0,20)),'disc',{'ext':q},5)[0]-1) for q in (4,5)],flush=True)
