"""Independent arbitrary-precision solution, using only the published BP recursion.
No twisted kernels, Schur factorization or double-precision Bethe parameters
are used to calculate the reference values."""
from gas import save_csv
from spectrum import spectrum,ground,bp
from mpmath import mp
from functools import lru_cache
from math import factorial
import argparse

@lru_cache(maxsize=12)
def rule(m,dps):return mp.gauss_quadrature(m,'legendre')

def reference(c,m,dps,kmax):
    mp.dps=dps;c=mp.mpf(c)
    t,r=rule(m,dps)
    q=mp.pi*c/(c+mp.mpf('1.6'))
    d0=mp.matrix(m,m)
    for a in range(m):
        for b in range(m):d0[a,b]=t[a]-t[b]
    one=mp.ones(m,1)
    for j in range(20):
        w=r*(q/(2*mp.pi))
        x=q*t
        P=mp.matrix(m,m)
        for a in range(m):
            for b in range(m):P[a,b]=2*c*w[b]/(c*c+(x[a]-x[b])**2)
        A=mp.eye(m)-P
        Z=mp.lu_solve(A,one)
        err=mp.fdot(w,Z)-1
        if abs(err)<mp.mpf(10)**(-dps+9):break
        Zq=1+sum(2*c*w[t0]*Z[t0]/(c*c+(q-x[t0])**2) for t0 in range(m))
        q-=mp.pi*err/Zq**2
    else:raise ValueError('ground state solve did not converge')
    R=mp.inverse(A)
    U=mp.matrix(m,m)
    for a in range(m):
        for b in range(m):U[a,b]=P[a,b]*(x[a]-x[b])/c
    B={1:Z,0:mp.zeros(m,1),-1:mp.zeros(m,1)}
    a=[mp.mpf(1)]
    for i in range(1,kmax+1):
        if i>1:
            l=2*i-2
            B[l]=R*(-P*B[l-2]+U*(2*B[l-1]-B[l-3]))
            B[l+1]=R*(U*B[l]-P*B[l-1])
        a.append((2/c)*sum(mp.fdot(w,B[2*j-1])*a[i-j] for j in range(1,i+1))/i)
    return q,[v*factorial(i)**2*(c/2)**i for i,v in enumerate(a)]
def run(full=True):
    cases=[(2,48,86,9),(5,32,95,9),(10,25,100,9),(100,21,145,8)] if full else [(5,25,75,7)]
    rows=[]
    for c,m,dps,kmax in cases:
        print('Reference',c,m,dps,flush=True)
        q,y=reference(c,m,dps,kmax)
        q2,z=reference(c,m+6,dps+15,kmax)
        g=ground(c,1.,108)
        p=spectrum(g,kmax,full=True,tol=1.e-55)
        na=bp(g,kmax)
        print('  fine q',mp.nstr(q2,30),'coarse-to-fine',mp.nstr(abs(q2-q),4),flush=True)
        for k in range(2,kmax+1):
            a=z[k]; diff=abs((a-y[k])/a)
            err=abs((p['C'][k]-a)/a);naerr=abs((na[k]-a)/a)
            print('k=%2d'%k,mp.nstr(a,17),'mp difference',mp.nstr(diff,3),'spectral relative',mp.nstr(err,4),'BP64 relative',mp.nstr(naerr,3),flush=True)
            rows.append(dict(c=c,k=k,m_coarse=m,m_fine=m+6,working_digits=dps+15,reference=mp.nstr(a,25),
                mp_relative_difference=mp.nstr(diff,8),spectrum=p['C'][k],spectrum_relative_error=mp.nstr(err,8),
                BP64=na[k],BP64_relative_error=mp.nstr(naerr,8)))
        save_csv('precision.csv' if full else 'precision_smoke.csv',rows)
    assert all(float(row['mp_relative_difference'])<1.e-13 for row in rows)
    assert all(float(row['spectrum_relative_error'])<5.e-7 for row in rows)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--quick',action='store_true')
    run(not parser.parse_args().quick)