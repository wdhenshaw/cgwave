#!/usr/bin/env python3
"""
Normal-mode stability analysis of the discrete interface conditions for GDM materials, fourth order in space and second order
in time (explicit, no upwinding). See the section "Plan: GDM with fourth order in space and second order in time" in cgWave.pdf.

Two domains [-1,0] and [0,1] (Cartesian, same grid spacing), Fourier modes exp(i theta j) in the tangential direction(s).
In each domain (a0,a1 already divided by alphaP, as in the code):
     u_tt = c^2 Delta u - alphaP * sum_m P_m,tt
     P_m,tt + b1_m P_m,t + b0_m P_m = a0_m u + a1_m u_t
Scheme (second order in time, Delta_4h in space): D+tD-t U = c^2 Delta_4h U - alphaP D+tD-t P,
     D+tD-t P_m + b1_m D0t P_m + b0_m P_m = a0_m U + a1_m D0t U  (closed form at each point, as in advWave updateDispersive).
Interface conditions at t^{n+1} (unknowns: ghost values U_k(-1), U_k(-2)):
     [ kappa n.grad_4h U ] = 0,
     the virtual step of the scheme from t^{n+1} gives the same U^{n+2} on both sides
       (equivalent to [ beta c^2 Delta_4h U - alphaP F_P ] = 0 of gdmInterfaceMacros.h),
     D+^5 U_k(-2) = 0 (extrapolation).
For non-dispersive materials (npv=0) with damping this is the same as interface conditions option 1.
"""
import numpy as np, itertools
from math import comb

class Mat:
    def __init__(s,rho=1.,kappa=1.,alphaP=1.,gdm=(),damp=0.):
        s.rho=rho; s.kappa=kappa; s.c2=kappa/rho; s.alphaP=alphaP; s.gdm=list(gdm); s.damp=damp   # gdm: list of (a0,a1,b0,b1)

def growth(m1,m2,N,cfl,theta,ext=5):
    h=1./N; nd=1+len(theta)
    cmax=np.sqrt(max(m1.c2,m2.c2))
    dt=cfl*np.sqrt(3)/2*h/(cmax*np.sqrt(nd))
    st=[np.sin(t/2)**2 for t in theta]
    lam4=-sum(4*s/h**2*(1+s/3) for s in st)
    n=N+3                    # indices -2,-1,0..N  (u[2] = interface)
    mats=(m1,m2)
    # state: for each side u^n, u^{n-1} (n values), P_m^n, P_m^{n-1} (n values each)
    sizes=[]
    for m in mats: sizes += [n,n] + [n,n]*len(m.gdm)
    S=sum(sizes); Y=np.eye(S); off=0; st_=[]
    for m in mats:
        d={'u':Y[off:off+n],'um':Y[off+n:off+2*n]}; off+=2*n
        d['p']=[];d['pm']=[]
        for _ in m.gdm:
            d['p'].append(Y[off:off+n]); d['pm'].append(Y[off+n:off+2*n]); off+=2*n
        st_.append(d)
    def lap(u):
        ue=np.vstack([u,-u[n-2:n-3:-1],-u[n-3:n-4:-1]])   # odd reflection at the far boundary
        i=np.arange(2,n)
        out=np.zeros_like(u)
        out[i]=(-ue[i+2]+16*ue[i+1]-30*ue[i]+16*ue[i-1]-ue[i-2])/(12*h*h)+lam4*ue[i]
        return out
    def step(m,u,um,p,pm,L):
        "one step of the scheme (pointwise given the Laplacian L of u): returns un, pn"
        a=m.alphaP; dd=m.damp
        beta=0.; rhsP=0.; pSum=0.; rh=[]; bv=[]
        for (a0,a1,b0,b1),pv,pvm in zip(m.gdm,p,pm):
            betav=1./(1.+.5*dt*b1); bv.append(betav)
            beta=beta+.5*dt*a1*betav
            r=2*pv-pvm+.5*dt*(b1*pvm-a1*um)+dt**2*(-b0*pv+a0*u); rh.append(r)
            rhsP=rhsP+betav*r; pSum=pSum+2*pv-pvm
        rhsE=(2*u-(1-.5*dd*dt)*um)+m.c2*dt**2*L+a*(pSum-rhsP)
        un=rhsE/(1.+.5*dd*dt+a*beta)
        pn=[bv[k]*(.5*dt*m.gdm[k][1]*un+rh[k]) for k in range(len(m.gdm))]
        return un,pn
    new=[]
    for m,d in zip(mats,st_):
        un,pn=step(m,d['u'],d['um'],d['p'],d['pm'],lap(d['u']))
        un[n-1]=0; un[0:2]=0
        new.append((un,pn))
    e=[np.sqrt(m.rho*m.kappa) for m in mats]          # impedance rho*c
    wI=(e[0]*new[0][0][2]+e[1]*new[1][0][2])/(e[0]+e[1])
    for k in (0,1): new[k][0][2]=wI
    ex=[-(-1)**j*comb(ext,j) for j in range(1,ext+1)]
    def fill(g):
        w=[]
        for k in (0,1):
            a=new[k][0].copy(); a[1]=g[k]; a[0]=sum(ex[j-1]*a[j] for j in range(1,ext+1)); w.append(a)
        return w
    def F(w):
        I=2
        d1=[(8*(x[I+1]-x[I-1])-(x[I+2]-x[I-2]))/(12*h) for x in w]
        r0=-mats[0].kappa*d1[0]-mats[1].kappa*d1[1]     # side 1: x=-xi
        # virtual step at the interface point from (U^{n+1},U^n,P^{n+1},P^n)
        v=[]
        for k in (0,1):
            m=mats[k]; d=st_[k]
            L=((-w[k][I+2]+16*w[k][I+1]-30*w[k][I]+16*w[k][I-1]-w[k][I-2])/(12*h*h)+lam4*w[k][I])
            uv,_=step(m,w[k][I],d['u'][I],[pp[I] for pp in new[k][1]],[pp[I] for pp in d['p']],L)
            v.append(uv)
        return np.array([r0,v[0]-v[1]])
    g0=np.zeros((2,S)); f=F(fill(g0)); A=np.zeros((2,2))
    for mm in (0,1):
        g=g0.copy(); g[mm]=1.; A[:,mm]=(F(fill(g))-f)[:,0]
    w=fill(-np.linalg.solve(A,f))
    rows=[]
    for k in (0,1):
        rows += [w[k],st_[k]['u']]
        for pp,pn in zip(st_[k]['p'],new[k][1]): rows += [pn,pp]
    M=np.vstack(rows)
    return max(abs(np.linalg.eigvals(M))),dt

def worst(m1,m2,N=20,cfl=.9,nd=2,nth=11,ext=5):
    th=np.linspace(0,np.pi,nth)
    L=[(t,) for t in th] if nd==2 else [(a,b) for a,b in itertools.combinations_with_replacement(th[::2],2)]
    best=(0,None,0)
    for t in L:
        r,dt=growth(m1,m2,N,cfl,t,ext)
        if r>best[0]: best=(r,t,dt)
    return best

if __name__=='__main__':
    def show(lbl,m1,m2,cfls=(.9,.5,.1,.02),**kw):
        o=[]
        for c in cfls:
            r,t,dt=worst(m1,m2,cfl=c,**kw); o.append('%10s'%('0' if r-1<1e-7 else '%.2e'%(np.log(r)/dt)))
        print('%-46s'%lbl+' '.join(o),flush=True)
    print('growth rate log(rho)/dt of the worst mode (0 = stable), cfl = .9 .5 .1 .02')
    nd=lambda **k: Mat(**k)
    mild=[(1,.1,1,.1)]; mild2=[(1,.1,1,.1),(1.1,.15,1.5,.2)]; m2c=[(2,.2,3,.3)]
    print('-- checks: non-dispersive (compare interfaceStability.py)')
    show('nd, d=0',nd(rho=1,kappa=2),nd(rho=2,kappa=3))
    show('nd, d=[0,20]',nd(rho=1,kappa=2),nd(rho=2,kappa=3,damp=20))
    # Note: GDM coefficients must give a passive material, otherwise the PDE itself has growing modes
    #   (e.g. a1=10, b1=0.1 or b0=1e3, a0=1 grow at the rate given by the dispersion relation).
    def maxReS(m):
        "largest real part of the roots of the GDM dispersion relation (PDE growth rate)"
        best=-1e9
        for lam in np.linspace(0,300,601):
            P=np.poly1d([1.,0.,lam**2])
            den=np.poly1d([1.]); num=np.poly1d([0.])
            for (a0,a1,b0,b1) in m.gdm:
                d=np.poly1d([1.,b1,b0]); num=num*d+den*np.poly1d([m.alphaP*a1,m.alphaP*a0]); den=den*d
            # s^2 (1 + alphaP*sum chi) + lam^2 = 0  ->  s^2 (den+num) + lam^2 den = 0
            best=max(best,max(np.roots(np.poly1d([1.,0.,0.])*(den+num)+lam**2*den).real))
        return best
    cases2=[('GDM mild | none',Mat(1,2,1,mild),nd(rho=2,kappa=3)),
            ('GDM mild | GDM (2,.2,3,.3)',Mat(1,2,1,mild),Mat(2,3,1,m2c)),
            ('GDM npv=2 alphaP=.5 | GDM',Mat(1,2,.5,mild2),Mat(2,3,1,m2c)),
            ('GDM (1,100,1,100) | none',Mat(1,2,1,[(1,100,1,100)]),nd(rho=2,kappa=3)),
            ('GDM (1,50,1,50) alphaP=5 | none',Mat(1,2,5,[(1,50,1,50)]),nd(rho=2,kappa=3)),
            ('GDM (1e3,10,1e3,30) | none',Mat(1,2,1,[(1e3,10,1e3,30)]),nd(rho=2,kappa=3)),
            ('GDM (1e3,1,1e3,10) | GDM (1,100,1,200)',Mat(1,2,1,[(1e3,1,1e3,10)]),Mat(2,3,1,[(1,100,1,200)])),
            ('GDM (1e4,10,1e4,100) | none',Mat(1,2,1,[(1e4,10,1e4,100)]),nd(rho=2,kappa=3)),
            ('GDM Drude (1,0,0,1) | none',Mat(1,2,1,[(1,0,0,1)]),nd(rho=2,kappa=3)),
            ('GDM (1,.1,1,100) | none',Mat(1,2,1,[(1,.1,1,100)]),nd(rho=2,kappa=3)),
            ('GDM (100,.1,100,.1) | none',Mat(1,2,1,[(100,.1,100,.1)]),nd(rho=2,kappa=3)),
            ('GDM (5,20,1,25) | GDM mild, rho=.1',Mat(1,2,1,[(5,20,1,25)]),Mat(.1,3,1,mild))]
    print('-- 2D, N=20  (PDE growth rate max Re(s) of each material in brackets)')
    for lbl,a,b in cases2: show('%s [%.0e,%.0e]'%(lbl,maxReS(a),maxReS(b)) if False else lbl,a,b)
    print('-- 3D, N=10')
    for lbl,a,b in [cases2[0],cases2[2],cases2[3],cases2[6]]: show(lbl,a,b,nd=3,cfls=(.9,.5,.1))
    print('-- 2D, N=40, cfl .9 .1')
    for lbl,a,b in [cases2[0],cases2[3],cases2[6]]: show(lbl,a,b,N=40,cfls=(.9,.1))
