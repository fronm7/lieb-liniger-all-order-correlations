"""Exact, independent test of contact and rapidity-insertion formulas via subset sums."""
from sympy import Matrix, Rational as Q, prod, eye, diag, ones, zeros, symbols, diff, cancel
from itertools import combinations
from math import factorial

def check(x,w,c):
    m=len(x)
    W=diag(*w)
    phi=Matrix(m,m,lambda i,j: 2*c/(c*c+(x[i]-x[j])**2))
    psi=Matrix(m,m,lambda i,j: 2*(x[i]-x[j])/(c*c+(x[i]-x[j])**2))
    A=eye(m)-phi*W
    V=Matrix(m,max(m,3),lambda i,j:x[i]**j)
    H=A.inv()*V
    pol=[[Q(l==0)]+[Q(0)]*m for l in range(3)]
    for k in range(1,m+1):
        for S in combinations(range(m),k):
            value=(prod(w[i] for i in S)*prod((x[j]-x[i])/((x[j]-x[i])**2+c**2) for i,j in combinations(S,2))*H.extract(S,range(k)).det())
            pol[0][k]+=value
            for l in [1,2]:
                pol[l][k]+=value*sum(x[i]**l for i in S)
    for nnum in range(-2,m+4):
        if not nnum: continue
        a=Q(nnum,4)
        co=(1-a*a)/(1+a*a); si=2*a/(1+a*a); u=2*(1-co)/c
        G,Y1,Y2=[sum(f*u**i for i,f in enumerate(pt)) for pt in pol]
        d3=sum(f*i*(i-1)*(i-2)*u**(i-3) for i,f in enumerate(pol[0]) if i>2)
        D=eye(m)-(co*phi+si*psi)*W
        assert D.det()==G*A.det()
        M=V[:,:3].T*W*D.inv()*V[:,:3]
        y1=u*G*(M[0,1]+M[1,0])/2
        y2=u*G*(M[0,2]+M[1,1]+M[2,0]-c*co*(M[0,1]-M[1,0])/(2*si))/3-c*u**2*d3/3
        assert y1==Y1,(x,u,'p',y1,Y1)
        assert y2==Y2,(x,u,'p^2',y2,Y2,c*u**2*d3/3)
    print('PASS',m,'nodes, c =',c,'insertion moments r=1,2 and contact at',m+5,'rational twists',flush=True)
if __name__=='__main__':
    for n in range(1,10):
        x=[Q(z,3) for z in [2,-7,5,0,11,3,-3,-12,10][:n]]
        w=[Q(2*i+1,50+11*i) for i in range(n)]
        check(x,w,Q(n+3,5))
    check([Q(-3),Q(2),Q(1),Q(4),Q(0)],[Q(2,3),Q(-4,9),Q(0),Q(7,45),Q(2,15)],Q(4,3))