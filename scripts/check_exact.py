from sympy import Matrix, Rational as Q, prod, eye, diag, ones, zeros
from itertools import combinations
from math import factorial
def exact_case(x,w,c,extra=3):
    n=len(x); idx=range(n); W=diag(*w)
    F=Matrix(n,n,lambda i,j: 2*c/(c*c+(x[i]-x[j])**2))
    U=Matrix(n,n,lambda i,j: 2*(x[i]-x[j])/(c*c+(x[i]-x[j])**2))
    A=eye(n)-F*W
    V=Matrix(n,n,lambda i,j:x[i]**j)
    R=A.inv()
    H=R*V
    p=[Q(1)]
    for k in range(1,n+1):
        p.append((2/c)**k*sum(prod(w[i] for i in S)*prod((x[j]-x[i])/((x[j]-x[i])**2+c**2) for i,j in combinations(S,2))*H.extract(S,range(k)).det() for S in combinations(idx,k)))
    for r in range(0,n+1):
        a=Q(r,3)
        co=(1-a*a)/(1+a*a); si=2*a/(1+a*a)
        val=(eye(n)-(co*F+si*U)*W).det()/A.det()
        assert val==sum(px*(1-co)**i for i,px in enumerate(p))
    b={i:zeros(n,1) for i in range(-4,1)}
    b[1]=R*ones(n,1)
    g=[Q(1)]
    for j in range(1,n+extra+1):
        if j>=2:
            l=2*j-2
            b[l]=R*(-F*W*b[l-2]+U*W*(2*b[l-1]-b[l-3]))
            b[l+1]=R*(U*W*b[l]-F*W*b[l-1])
        g.append((2/c)*sum((ones(1,n)*W*b[2*i-1])[0]*g[j-i] for i in range(1,j+1))/j)
    assert g==p+[Q(0)]*extra
    print('PASS',n,'nodes, c =',c,'PoZ, twisted determinant, BP incl. zeros to',n+extra,flush=True)
if __name__=='__main__':
    for n in range(1,9):
        xs=[Q(z,3) for z in [2,-7,5,0,11,3,-3,-12][:n]]
        ws=[Q(2*i+1,50+11*i) for i in range(n)]
        exact_case(xs,ws,Q(n+3,5))
    exact_case([Q(-3),Q(2),Q(1),Q(4),Q(0)],[Q(2,3),Q(-4,9),Q(0),Q(7,45),Q(2,15)],Q(4,3),6)
