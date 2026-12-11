#!/usr/bin/env python3
"""
Normal-mode stability analysis of the interface conditions for explicit time-stepping (FD2 in time, order 4 in space),
two materials, Cartesian grids, no upwind dissipation. See the section "Plan: discrete (implicit-style) interface
conditions for explicit time-stepping" in cgWave.pdf.

Two domains, [-1,0] and [0,1], N points per unit length, Fourier mode exp(i theta j) in each tangential direction
(theta list: one value in 2D, two values in 3D). The code forms the matrix that advances one time-step and computes its
spectral radius rho. Growth rate: log(rho)/dt.

Each side uses the coordinate xi>=0 pointing away from the interface, u[0:2]= ghost (-2,-1), u[2]=interface.
    side 1 : x=-xi,  side 2 : x=xi
"""
import numpy as np, itertools
DN=4   # stencil half-width stored on the far side

class P:  # parameters
    def __init__(s,N=20,cfl=.9,rho=(1.,2.),kappa=(2.,3.),beta=(0.,0.),d=(0.,0.),nd=2):
        s.N=N; s.h=1./N; s.rho=rho; s.kappa=kappa; s.beta=beta; s.d=d; s.nd=nd
        s.c=[np.sqrt(kappa[k]/rho[k]) for k in (0,1)]
        s.cfl=cfl
        s.dt=cfl*np.sqrt(3)/2*s.h/(max(s.c)*np.sqrt(nd))
        s.D=[1+s.d[k]*s.dt/2 for k in (0,1)]

W5=np.array([5.,-10,10,-5,1])

def rows(p,u,I=2):
    "normal derivatives at the interface: u[:,cols], first index = grid index, interface at I"
    h=p.h
    d1=(8*(u[I+1]-u[I-1])-(u[I+2]-u[I-2]))/(12*h)
    d2=(-u[I+2]+16*u[I+1]-30*u[I]+16*u[I-1]-u[I-2])/(12*h*h)
    d3=(u[I+2]-2*u[I+1]+2*u[I-1]-u[I-2])/(2*h**3)
    d4=(u[I+2]-4*u[I+1]+6*u[I]-4*u[I-1]+u[I-2])/h**4
    d1b=(u[I+1]-u[I-1])/(2*h)
    d2b=(u[I+1]-2*u[I]+u[I-1])/h**2
    return d1,d2,d3,d4,d1b,d2b

def growth(p,theta,cond,opt):
    """cond='compat' : compatibility conditions ; opt dict: 'r1': 'bdf'|'disc'|None, 'qt': 0/1, 'lut': 0/1, 'lu':0/1 , 'side': 0|1|'large'
       cond='disc'   : discrete conditions with extrapolation of order opt['ext']"""
    h=p.h; dt=p.dt; N=p.N; dj=p.d[0]-p.d[1]
    st=[np.sin(t/2)**2 for t in theta]
    lam4=-sum(4*s/h**2*(1+s/3) for s in st)   # 4th-order tangential Laplacian
    lam2=-sum(4*s/h**2 for s in st)
    nb=len(theta)
    own2=-2*nb/h**2; nbr2=lam2-own2           # own-line and neighbour parts of lam2
    n=N+3                                       # indices: -2,-1,0..N
    S=4*n
    Y=np.eye(S)
    un=[Y[0:n],Y[n:2*n]]; um=[Y[2*n:3*n],Y[3*n:4*n]]
    c=p.c; ka=p.kappa; be=p.beta
    new=[]
    for k in (0,1):
        ue=np.vstack([un[k],-un[k][n-2:n-3:-1],-un[k][n-3:n-4:-1]])   # odd reflection at xi=1
        v=np.zeros((n,S))
        i=np.arange(2,n)
        lap=(-ue[i+2]+16*ue[i+1]-30*ue[i]+16*ue[i-1]-ue[i-2])/(12*h*h)+lam4*ue[i]
        v[i]=((2*un[k][i]-(1-p.d[k]*dt/2)*um[k][i]+dt**2*(c[k]**2*lap-be[k]*un[k][i]))/p.D[k])
        v[n-1]=0
        new.append(v)
    e=[p.rho[k]*c[k] for k in (0,1)]
    wI=(e[0]*new[0][2]+e[1]*new[1][2])/(e[0]+e[1])
    for k in (0,1): new[k][2]=wI
    wIn=un[0][2]; wIm=um[0][2]
    if cond=='disc':
        # unknown ghosts g=(u1(-1),u2(-1)), u(-2) by extrapolation order q: sum_j (-1)^j C(q,j) u(-2+j)=0
        from math import comb
        q=opt.get('ext',5)
        ex=[-(-1)**j*comb(q,j) for j in range(1,q+1)]   # u(-2)=sum ex[j-1] u(-2+j)
        def fill(g):
            w=[]
            for k in (0,1):
                a=new[k].copy()
                a[1]=g[k]; a[0]=sum(ex[j-1]*a[j] for j in range(1,q+1)); w.append(a)
            return w
        def F(w):
            r=[rows(p,w[k]) for k in (0,1)]
            L=[c[k]**2*(r[k][1]+lam4*w[k][2])-be[k]*w[k][2] for k in (0,1)]
            return np.array([-ka[0]*r[0][0]-ka[1]*r[1][0],
                             p.D[1]*L[0]-p.D[0]*L[1]-dj*(w[0][2]-wIn)/dt])
        g0=np.zeros((2,S)); 
        f=F(fill(g0)); A=np.zeros((2,2))
        for m in (0,1):
            g=g0.copy(); g[m]=1.; A[:,m]=(F(fill(g))-f)[:,0]
        w=fill(-np.linalg.solve(A,f))
    else:
        side=opt.get('side','large')
        sd=(0 if p.d[0]>=p.d[1] else 1) if side=='large' else side
        sg=1. if sd==0 else -1.
        g5=[a.copy() for a in new]
        for a in g5:
            a[1]=sum(W5[j]*a[2+j] for j in range(5)); a[0]=sum(W5[j]*a[1+j] for j in range(5))
        Dt=lambda a,b,cc: (3*a-4*b+cc)/(2*dt)
        dwI=Dt(wI,wIn,wIm)
        def row01(w):
            r=[rows(p,w[k]) for k in (0,1)]
            L4=[r[k][1]+lam4*wI for k in (0,1)]
            r0=-ka[0]*r[0][0]-ka[1]*r[1][0]
            if opt.get('r1')=='disc':
                L=[c[k]**2*L4[k]-be[k]*wI for k in (0,1)]
                r1=p.D[1]*L[0]-p.D[0]*L[1]-dj*(wI-wIn)/dt
            else:
                r1=c[0]**2*L4[0]-c[1]**2*L4[1]-(be[0]-be[1])*wI
                if opt.get('r1')=='bdf': r1=r1-dj*dwI
            return r,L4,r0,r1
        # stage I: second-order predictor (assignInterfaceGhost22r(PREDICT_ORDER_4))
        _,_,f0,f1=row01(g5)
        D1,D2=(p.D[1],p.D[0]) if opt.get('r1')=='disc' else (1.,1.)
        A=np.array([[ka[0]/(2*h),ka[1]/(2*h)],[D1*c[0]**2/h**2,-D2*c[1]**2/h**2]])
        dg=-np.linalg.solve(A,np.array([f0,f1]))
        for k in (0,1): g5[k][1]+=dg[k]
        gp=[g5[k][1].copy() for k in (0,1)]        # predicted ghost values used at neighbouring tangential points
        def F(w):
            r,L4,r0,r1=row01(w)
            R2=[];R3=[]
            for k in (0,1):
                d1,d2,d3,d4,d1b,d2b=r[k]
                g1=w[k][1]
                # u_xi,tt : own-line new ghost, neighbours use predicted ghost
                uxtt=own2*(w[k][3]-g1)/(2*h)+nbr2*(w[k][3]-gp[k])/(2*h)
                uxxtt=own2*(w[k][3]-2*w[k][2]+g1)/h**2+nbr2*(w[k][3]-2*w[k][2]+gp[k])/h**2
                sn=-1. if k==0 else 1.
                R2.append(sn*ka[k]*(c[k]**2*(d3+uxtt)-be[k]*d1))
                R3.append(c[k]**4*(d4+2*uxxtt+lam2**2*wI)-2*be[k]*c[k]**2*L4[k]+be[k]**2*wI)
            r2=R2[0]-R2[1]; r3=R3[0]-R3[1]
            if dj!=0. and (opt.get('qt') or opt.get('lut') or opt.get('lu')):
                sn=-1. if sd==0 else 1.
                ro=[rows(p,x) for x in (un[sd],um[sd])]
                if opt.get('qt'):
                    r2=r2-dj*Dt(sn*ka[sd]*r[sd][0],sn*ka[sd]*ro[0][0],sn*ka[sd]*ro[1][0])
                lo=[ro[j][1]+lam4*x[sd][2] for j,x in ((0,un),(1,um))]
                if opt.get('lut'):
                    r3=r3-2*dj*(c[sd]**2*Dt(L4[sd],lo[0],lo[1])-be[sd]*dwI)
                if opt.get('lu'):
                    r3=r3+sg*dj**2*(c[sd]**2*L4[sd]-be[sd]*wI-p.d[sd]*dwI)
            return np.array([r0,r1,r2,r3])
        def fill(g):
            w=[]
            for k in (0,1):
                a=new[k].copy(); a[1]=g[k]; a[0]=g[2+k]; w.append(a)
            return w
        g0=np.zeros((4,S)); f=F(fill(g0)); A=np.zeros((4,4))
        for m in range(4):
            g=g0.copy(); g[m]=1.; A[:,m]=(F(fill(g))-f)[:,0]
        w=fill(-np.linalg.solve(A,f))
    M=np.vstack([w[0],w[1],un[0],un[1]])
    return max(abs(np.linalg.eigvals(M)))

def worst(p,cond,opt,nth=11):
    "max growth over the tangential modes"
    th=np.linspace(0,np.pi,nth)
    L=[(t,) for t in th] if p.nd==2 else [(a,b) for a,b in itertools.combinations_with_replacement(th[::2],2)]
    r=[(growth(p,t,cond,opt),t) for t in L]
    m=max(r); return m[0],m[1],np.log(m[0])/p.dt

COND={
 'a  compat, no [d] terms'  :('compat',{}),
 'a1 compat, row1 [d] only' :('compat',{'r1':'bdf'}),
 'b  compat, all [d] terms' :('compat',{'r1':'bdf','qt':1,'lut':1,'lu':1}),
 'b1 compat, q_t'           :('compat',{'r1':'bdf','qt':1}),
 'b2 compat, L u_t, no q_t' :('compat',{'r1':'bdf','lut':1,'lu':1}),
 'b3 compat, q_t+L u_t'     :('compat',{'r1':'bdf','qt':1,'lut':1}),
 'c4 disc, ext 4'           :('disc',{'ext':4}),
 'c5 disc, ext 5'           :('disc',{'ext':5}),
 'c6 disc, ext 6'           :('disc',{'ext':6}),
 'd  compat, row1 disc'     :('compat',{'r1':'disc'}),
}
if __name__=='__main__':
    import sys
    def table(title,keys,cases,cfls,**kw):
        print('\n== '+title+'   entries: growth rate log(rho)/dt (0 = rho-1 < 1e-7)')
        print('%-28s'%''+' '.join('%10s'%('cfl %g'%x) for x in cfls))
        for d in cases:
            for k in keys:
                o=[]
                for cf in cfls:
                    p=P(cfl=cf,d=d,**kw); r,t,g=worst(p,*COND[k]); o.append('%10s'%('0' if r-1<1e-7 else '%.2e'%g))
                print('%-28s'%k[:27]+' '.join(o)+'   d=%s'%(d,),flush=True)
    C=[.9,.5,.1,.02]
    ab=['a1 compat, row1 [d] only','b  compat, all [d] terms','b1 compat, q_t','b2 compat, L u_t, no q_t','b3 compat, q_t+L u_t']
    cs=['c4 disc, ext 4','c5 disc, ext 5','c6 disc, ext 6','d  compat, row1 disc']
    table('2D N=20, present conditions, d=0',['a  compat, no [d] terms','c4 disc, ext 4','c5 disc, ext 5','c6 disc, ext 6'],[(0,0),(2,2)],C,N=20)
    table('2D N=20, d terms tried',ab,[(0,2),(0,20)],C,N=20)
    table('2D N=20, new',cs,[(0,2),(0,20),(0,50),(20,0)],C,N=20)
    table('3D N=10, d terms tried',ab,[(0,2),(0,20)],[.5,.1],N=10,nd=3)
    table('3D N=10, new',cs,[(0,0),(0,20),(0,50),(20,0)],[.9,.5,.1],N=10,nd=3)
