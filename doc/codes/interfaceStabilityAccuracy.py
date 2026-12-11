# Accuracy of the two-domain eigenvalues for different interface conditions (run in this directory)
import numpy as np, interfaceStability as S
from scipy.optimize import root
ev=[None]; o=np.linalg.eigvals
def cap(M): ev[0]=o(M); return ev[0]
np.linalg.eigvals=cap
def exact(p,ky,s0):
    def f(x):
        s=x[0]+1j*x[1]; k=[np.sqrt(-(s*s+p.d[i]*s+p.beta[i])/p.c[i]**2-ky**2+0j) for i in (0,1)]
        r=sum(p.kappa[i]*k[i]*np.cos(k[i])*np.sin(k[1-i]) for i in (0,1)); return [r.real,r.imag]
    z=root(f,[s0.real,s0.imag],tol=1e-13); s=complex(*z.x)
    return s if max(abs(np.array(f(z.x))))<1e-9 and abs(s-s0)<1. else None
for d in [(0,0),(2,2),(0,2),(0,20)]:
  for name,c,opt in [('present (no [d])','compat',{}),('compat all [d]','compat',{'r1':'bdf','qt':1,'lut':1,'lu':1}),('disc ext4','disc',{'ext':4}),('disc ext5','disc',{'ext':5})]:
    out=[]
    for N in (10,20,40,80):
        p=S.P(N=N,cfl=.9,d=d); p.dt=.1*(10/N)**2*.1; p.D=[1+d[k]*p.dt/2 for k in (0,1)]   # dt ~ h^2
        S.growth(p,(np.pi*p.h,),c,opt); s=np.log(ev[0].astype(complex))/p.dt
        # exact modes found by refining all low-frequency numerical modes of a fine grid
        if N==10:
            p2=S.P(N=60,cfl=.05,d=d); S.growth(p2,(np.pi*p2.h,),'disc',{'ext':5}); s2=np.log(ev[0].astype(complex))/p2.dt
            E=[]
            for z in s2:
                if 4<z.imag<14:
                    e=exact(p2,np.pi,z)
                    if e is not None and abs(e-z)<.05 and all(abs(e-x)>1e-6 for x in E): E.append(e)
        out.append(max(min(abs(s-e)) for e in E))
    print(d,name.ljust(20),len(E),'modes; max err',' '.join('%.2e'%x for x in out),' rates',' '.join('%.1f'%np.log2(out[i]/out[i+1]) for i in range(3)),flush=True)
