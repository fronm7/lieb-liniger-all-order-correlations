"""Cancellation-resistant contact algorithm using the two Cauchy Gram matrices.
The trace tail reported here bounds truncation in exact arithmetic only.
For large k compare the arbitrary-precision variant separately.
"""
from gas import *
from scipy.linalg import svd,svdvals,cholesky
from scipy.special import gammaln

def factor(x,w,c,tol=1.e-31,maxrank=None):
    if maxrank is None: maxrank=len(x)
    d=w/c
    r=np.ones(len(x),complex)
    cols=[]; piv=[]
    for j in range(maxrank):
        diag=d*abs(r)**2
        if diag.sum()<tol or diag.max()==0:break
        i=np.argmax(diag); piv.append(i)
        t=1j*(x-x[i])
        cols.append(np.sqrt(c*w)*r/(c+t))
        r*=t/(c+t)
    return np.column_stack(cols),np.dot(d,abs(r)**2),piv

def actual_y(a,T,limit=5.e-14):
    """Roots of y I - A - y^2 B, via singular values of the projected resolvent."""
    y=a.copy(); m=len(a)
    N=np.searchsorted(-a,-limit)
    # Restrict the small SVDs only when their omitted contribution is negligible.
    m1=min(m,max(N+6,np.searchsorted(-a,-2.e-23)+1))
    sq=np.sqrt(a[:m1])
    J=np.eye(m1,dtype=complex); T=T[:m1,:m1]
    def eig(v,j):
        r=v*a[:m1]
        Z=J+(T*(r/(1-r)))@T.conj().T
        L=cholesky(Z,lower=True,check_finite=False)
        # Columns of (sqrt(a) L)^* are scaled by sqrt(a). SVD avoids subtraction.
        return svdvals(L.conj().T*sq,check_finite=False)[j]**2
    for j in range(N):
        def func(h):
            return h-eig(a[j]*h,j)/a[j]
        lo=1.-2.e-10
        hi=min(1./a[j],1./(1-a[0])+1.e-9)
        y[j]=a[j]*brentq(func,lo,hi,xtol=1.e-15,rtol=1.e-15)
    return y
def log_es(lam,kmax):
    out=np.full(kmax+1,-np.inf);out[0]=0.
    for a in lam:
        if a>0:out[1:]=np.logaddexp(out[1:],out[:-1]+np.log(a))
    return out
def elementary(lam,kmax):
    a=np.zeros(kmax+1);a[0]=1
    for l in lam:a[1:]+=a[:-1]*l
    return a

def spectrum(state,kmax=6,tol=1.e-31,limit=5.e-14,full=False):
    c,x,w=state['c'],state['x'],state['w']
    X,tail,piv=factor(x,w,c,tol)
    U,d,V=svd(X,full_matrices=False,check_finite=False,lapack_driver='gesvd')
    a=d*d
    T=U.conj().T@U.conj()
    y=actual_y(a,T,limit)
    lam=c*y/(1-y)**2
    Y=np.column_stack([X,X.conj()])
    M=np.eye(2*len(a))-Y.conj().T@Y
    logD=2*np.log(cholesky(M,check_finite=False,lower=True).diagonal().real).sum()
    check=np.log(y/a).sum()-2*np.log1p(-y).sum()+logD
    raw=elementary(lam,kmax)
    C=raw*np.array([float(factorial(j))**2 for j in range(kmax+1)])
    if full:
        return dict(C=C,lam=lam,a=a,tail=tail,rank=len(a),logD=logD,check=check,trace_err=lam.sum()-state['n'],piv=piv)
    return C

if __name__=='__main__':
    for c in [.5,2.,5.,10.,100.]:
        g=ground(c,1.,108)
        p=spectrum(g,8,full=True)
        print(c,'rank',p['rank'],'trace error',p['trace_err'],'log ratio error',p['check'],'tail',p['tail'])
        print('exact via spectrum',p['C'],'BP',bp(g,8))
        if c>10.:continue
        B2,B4=predict(c,5,7.,nt=36,m=78)[4:6]
        for t in [.12,.06,.03,.015]:
            sys=thermal(g,t,mp=16)
            pp=spectrum(sys,5,full=True)
            y=pp['C']-p['C'][:6]
            print('T',t,'rank',pp['rank'],'trace err',pp['trace_err'],'ratio err',pp['check'])
            print('T^2/predict',y[2:]/t**2/B2[2:],'T^4/predict',(y[2:]-t*t*B2[2:])/t**4/B4[2:])