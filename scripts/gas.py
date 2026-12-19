"""Numerical checks for the repulsive gas. Units hbar = 2m = kB = 1.
Weights always include the quadrature Jacobian and 1/(2*pi).
All calculations are deterministic. No network or external datasets.
"""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.special import roots_legendre,expit
from scipy.linalg import lu_factor,lu_solve,solve
from scipy.optimize import brentq
from math import factorial, pi, comb
from pathlib import Path
import csv
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
DATA.mkdir(exist_ok=True)
D2=pi*pi/6
D4=7*pi**4/360

def save_csv(name,rows):
    if not rows: return
    with (DATA/name).open('w',encoding='utf-8',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader(); w.writerows(rows)

def kernel(d,c):
    return 2*c/(d*d+c*c)
def tc(d,c,u):
    C=1-c*u/2
    s=np.sqrt((1-C*C)+0j)
    return (C+1j*s)/(c+1j*d)+(C-1j*s)/(c-1j*d)
def tk(d,c,u,j):
    """Taylor coefficient of order j of the twisted kernel, in its argument d."""
    C=1-c*u/2
    s=np.sqrt((1-C*C)+0j)
    return (C+1j*s)*(-1j)**j/(c+1j*d)**(j+1)+(C-1j*s)*1j**j/(c-1j*d)**(j+1)
def ground(c,n=1.,m=104):
    xx,ww=roots_legendre(m)
    def solve_at(q,full=False):
        x=xx*q;w=ww*q/(2*pi)
        A=np.eye(m)-kernel(x[:,None]-x[None,:],c)*w
        lu=lu_factor(A)
        h=lu_solve(lu,np.ones(m))
        if not full:return w@h-n
        E2=lu_solve(lu,x*x)
        row=kernel(q-x,c)*w
        Z=1+row@h
        mu=(q*q+row@E2)/Z
        e=E2-mu*h
        K=Z*Z
        vs=2*pi*n/K
        slope=2*q+row@lu_solve(lu,2*x)
        assert abs(slope/Z/vs-1)<1.e-10
        return dict(x=x,w=w,h=h,q=q,c=c,mu=mu,e=e,Z=Z,K=K,vs=vs,n=n,slope=slope)
    upper=min(3*np.sqrt(c*n),1.02*pi*n)
    q=brentq(solve_at,0.,upper,xtol=5.e-15,rtol=1.e-15)
    return solve_at(q,True)

def thermal(g,T,mp=18,cut=65.):
    """Solve the fixed-density Yang--Yang system by a coupled Newton method."""
    x0,w0,c,q,n=[g[k] for k in ('x','w','c','q','n')]
    h=T/g['slope']
    cap=np.sqrt(q*q+cut*T+0.6*abs(min(g['e'])))
    edges=sorted(set([0.,cap]+[q+z*h for z in (-48,-24,-12,-6,-3,0,3,6,12,24,48) if 0<q+z*h<cap]))
    xx,ww=roots_legendre(mp)
    panels=[]
    for a,b in zip(edges,edges[1:]):
        cnt=max(1,int(np.ceil((b-a)/(1.15*c))))
        for aa,bb in zip(np.linspace(a,b,cnt+1)[:-1],np.linspace(a,b,cnt+1)[1:]):
            panels.append(((aa+bb)/2+xx*(bb-aa)/2,ww*(bb-aa)/(4*pi)))
    x,w=[np.concatenate(v) for v in zip(*panels)]
    x=np.r_[-x[::-1],x];w=np.r_[w[::-1],w];m=len(x)
    mu=g['mu']
    e=x*x-mu+kernel(x[:,None]-x0,c)@(w0*g['e'])
    P=kernel(x[:,None]-x,c)*w
    for j in range(20):
        f=expit(-e/T)
        lu=lu_factor(np.eye(m)-P*f)
        r=e-x*x+mu+P@(T*np.logaddexp(0.,-e/T))
        H=lu_solve(lu,np.stack((np.ones(m),r),axis=1))
        Z,y=H.T
        err=w@(f*Z)-n
        if max(abs(err),np.max(abs(r)))<2.e-13:break
        grad=-w*f*(1-f)*Z*Z/T
        dmu=(err-grad@y)/(grad@Z)
        e-=y+dmu*Z
        mu+=dmu
    else:raise RuntimeError('thermal iteration')
    assert abs(err)<5.e-13 and e[-1]/T>43
    return dict(x=x,w=w*f,n=n,c=c,T=T,mu=mu,pressure_weights=w*(T*np.logaddexp(0.,-e/T)),e=e,base_w=w,steps=j,residual=max(abs(err),np.max(abs(r))),tail_eT=e[-1]/T)

def ring(g,m):
    c=g['c'];n=g['n']; length=m/n
    I=np.arange(m)-(m-1)/2
    x=2*I*g['q']/m
    for j in range(20):
        d=x[:,None]-x
        phi=kernel(d,c);D=length+phi.sum(axis=1)
        r=x*length+2*np.arctan(d/c).sum(axis=1)-2*pi*I
        if max(abs(r))<5.e-14*m:break
        x-=solve(np.diag(D)-phi,r,assume_a='pos')
    else:raise RuntimeError('ring')
    return dict(x=x,w=1./D,n=n,c=c,L=length,particles=m,residual=max(abs(r)))

def bp(s,kmax):
    """Independent Bastianello--Piroli recursion. Cancellation grows rapidly with k."""
    x,w,c=s['x'],s['w'],s['c'];m=len(x)
    d=x[:,None]-x
    P=kernel(d,c)*w
    G=d*P/c
    lu=lu_factor(np.eye(m)-P)
    b={i:np.zeros(m) for i in (-3,-2,-1,0)}
    b[1]=lu_solve(lu,np.ones(m))
    a=[1.]
    for j in range(1,kmax+1):
        if j>1:
            l=2*j-2
            b[l]=lu_solve(lu,-P@b[l-2]+G@(2*b[l-1]-b[l-3]))
            b[l+1]=lu_solve(lu,G@b[l]-P@b[l-1])
        a.append((2/c)*sum((w@b[2*i-1])*a[j-i] for i in range(1,j+1))/j)
    return np.array([v*factorial(i)**2*(c/2)**i for i,v in enumerate(a)])

def detlu(A):
    M,p=lu_factor(A,check_finite=False)
    # log product with phase is stable for the modest orders used here
    return (M,p),np.prod(M.diagonal())*((-1)**np.count_nonzero(p!=np.arange(len(p))))
def circle(rad,nt):
    return [rad*np.exp(2j*pi*(i+.5)/nt) for i in range(nt//2)]
def extract(y,rad,nt,kmax):
    vals=np.asarray(y);u=np.array(circle(rad,nt))
    return np.asarray([np.mean((vals.T/u**k).real,axis=-1)*factorial(k)**2 for k in range(kmax+1)])

def contour(s,kmax,rad,nt=32,loss=False):
    """Ground or excited-state contacts from the determinant. Optional marked sums."""
    assert nt%2==0
    x,w,c=s['x'],s['w'],s['c'];d=x[:,None]-x
    I=np.eye(len(x))
    D0=detlu(I-kernel(d,c)*w)[1];ys=[]
    for u in circle(rad,nt):
        lu,D=detlu(I-tc(d,c,u)*w)
        G=D/D0
        if loss:
            V=np.stack((np.ones(len(x)),x,x*x),axis=1)
            M=(V.T*w)@lu_solve(lu,V,check_finite=False)
            C=1-c*u/2;sine=np.sqrt(1-C**2+0j)
            ys.append([G,u*G*(M[0,1]+M[1,0])/2,u*G*(M[0,2]+M[2,0]+M[1,1]-c*C*(M[0,1]-M[1,0])/(2*sine))/3])
        else: ys.append(G)
    v=extract(ys,rad,nt,kmax+int(loss))
    if not loss:return v
    for k in range(2,kmax+1):
        v[k,2]-=c*k*(k-1)/(3*(k+1))*v[k+1,0]
    return v[:-1]

def prod1(a,b):
    return np.convolve(a,b)[:min(len(a),len(b))]
def div1(a,b):
    a=a.copy().astype(complex)
    for j in range(len(a)):
        a[j]=(a[j]-a[:j]@b[j:0:-1])/b[0]
    return a
def deriv1(a):
    return np.arange(1,len(a)+1)*np.r_[a[1:],0]
def prod2(a,b):
    return np.array([[a[0,0]*b[0,0], a[0,:]@b[0,::-1]],
                     [a[:,0]@b[::-1,0], np.sum(a*b[::-1,::-1])]])
def edge_coeff(g,kmax,rad,nt=32):
    """First and second functional derivatives from extended resolvent jets."""
    x,w,c,q=[g[k] for k in ('x','w','c','q')]
    edges=np.array([q,-q]);d=x[:,None]-x
    I=np.eye(len(x))
    def jets(u):
        lu,D=detlu(I-tc(d,c,u)*w)
        lrow=np.array([[tk(p-x,c,u,j) for j in range(5)] for p in edges])
        rcol=np.array([[(-1)**j*tk(x-p,c,u,j) for j in range(5)] for p in edges])
        L=lrow.reshape(10,-1)*w
        block=(L@lu_solve(lu,rcol.reshape(10,-1).T,check_finite=False)).reshape(2,5,2,5).transpose(0,2,1,3)
        diff=edges[:,None]-edges
        powers=[tk(diff,c,u,j) for j in range(9)]
        for a in range(5):
            for b in range(5):
                block[:,:,a,b]+=(-1)**b*comb(a+b,a)*powers[a+b]
        diag=np.array([[sum(block[i,i,a,j-a] for a in range(j+1)) for j in range(4)] for i in range(2)])
        return D,block,diag,lrow
    D0,R0,d0,lp=jets(0)
    epos=(lp[0]@(w*g['e'])).real+np.array([q*q-g['mu'],2*q,1.,0.,0.])
    assert abs(epos[0])<2.e-12
    z=(lp[0]@(w*g['h'])).real+[1,0,0,0,0]
    v=epos[1]
    S=R0[0,:,:,0].sum(axis=0).real
    E=-D2/(2*pi*v)*(S-S[0]*z/z[0])
    vj=deriv1(epos)
    L0=D2/(2*pi)*np.array([-vj[1]/v**3,1/v**2])
    L=np.array([L0,L0*[1,-1]])
    def S3(a):
        y=div1(a,vj)
        for j in range(3):
            y=div1(deriv1(y),vj)
        return y[0].real
    def M(a):
        # a is even after the two reflected rapidities are paired
        term=-2*a[1]*E[1]/v**3-2*a[0]*E[2]/v**3+3*a[0]*vj[1]*E[1]/v**4
        return (D4*S3(a)+D2*term)/pi
    vals=[]
    for u in circle(rad,nt):
        D,R,diag,_=jets(u)
        G=D/D0
        delta=d0-diag
        h2=np.zeros((2,2,2,2),dtype=complex)
        for i in range(2):
            for j in range(2):
                h2[i,j]=G*(np.outer(delta[i,:2],delta[j,:2])
                     +prod2(R0[i,j,:2,:2],R0[j,i,:2,:2].T)-prod2(R[i,j,:2,:2],R[j,i,:2,:2].T))
        pair=np.einsum('ia,jb,ijab->',L,L,h2)
        vals.append(np.r_[G,G*delta[0],pair])
    out=extract(vals,rad,nt,kmax)
    a0=out[:,0]; h1=out[:,1:5]; h2=out[:,-1]
    np.testing.assert_allclose(h1[1],prod1(z,z)[:4],rtol=3.e-9,atol=3.e-11)
    n2=2*L0@h1[1,:2]
    Fn=h1[:,0]/h1[1,0]
    diff=h1-np.outer(Fn,h1[1])
    Fnn=2*pi*diff[:,1]/g['K']**2
    B2=2*(diff[:,:2]@L0)
    B40=np.array([M(a) for a in diff])+(h2-Fn*h2[1])/2-n2*n2*Fnn/2
    return a0,Fn,Fnn,B2,B40,n2

def predict(c,kmax,rad,nt=32,m=88,n=1.,step=.004):
    g=ground(c,n,m)
    a0,Fn,Fnn,B2,B40,n2=edge_coeff(g,kmax,rad,nt)
    der=np.zeros(kmax+1); direct_der2=-30*a0
    for i,a,b in [(-2,1,-1),(-1,-8,16),(1,8,16),(2,-1,-1)]:
        g2=ground(c,n+i*step,m)
        val=edge_coeff(g2,kmax,rad,nt)
        der+=a*val[3];direct_der2+=b*val[0]
    B4=B40-n2*der/(12*step)
    direct_der2/=12*step**2
    return g,a0,Fn,Fnn,B2,B4,direct_der2

if __name__=='__main__':
    for c in [.5,2.,5.]:
        kmax=5
        result=predict(c,kmax,7.,nt=34,m=72)
        g,a0,Fn,Fnn,B2,B4,direct=result
        print('c, q, K',c,g['q'],g['K'])
        print('ground, Fn, Fnn, fd Fnn, B2, B4, bp-g')
        print(np.c_[a0,Fn,Fnn,direct,B2,B4,bp(g,kmax)-a0])
        for t in [.12,.06,.03,.015]:
            state=thermal(g,t,mp=14)
            meas=bp(state,kmax)
            print(t,'steps',state['steps'],len(state['x']),state['residual'])
            print('T2',((meas-a0)/t**2)[2:],'T4',((meas-a0-t*t*B2)/t**4)[2:])
        for p in [20,40,80,160]:
            state=ring(g,p);y=bp(state,kmax)
            print('m',p,'L^2 diff',((y-a0)*p**2)[2:], 'predicted',(-g['K']*Fnn/12)[2:])
        print('loss');print(contour(g,kmax,5.,36,True))