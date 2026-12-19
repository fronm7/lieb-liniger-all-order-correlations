"""Three independent calculations for the ground state: spectral coefficients,
uniformizing map, and a discretization of the fluctuation determinant."""
from spectrum import *
from scipy.special import expit, logsumexp
from scipy.fft import dct
from scipy.linalg import eigvalsh,solve_triangular
from scipy.optimize import minimize_scalar
from mpmath import mp
from math import log
mp.dps=40
CL=float(mp.sqrt(mp.pi)*mp.barnesg(mp.mpf('0.5'))**2)

class Uniformizer:
    def __init__(self,h):
        self.h=h
        self.r=r=np.exp(-np.arange(1,int(46/h)+3,2)*h)
        self.vm=brentq(self.der,.0,pi/2,xtol=3.e-16,rtol=1.e-15)
        self.b=self.value(self.vm)
    def value(self,v):
        r=self.r
        return np.sum(2*r*np.sin(2*v)/((1-r)**2+4*r*np.sin(v)**2))
    def der(self,v):
        r=self.r
        return np.sum(4*r*((1+r*r)*np.cos(2*v)-2*r)/((1-r)**2+4*r*np.sin(v)**2)**2)
    def chi(self,theta):
        if theta>pi/2: 
            x,y=self.chi(pi-theta)
            return -x,y
        if abs(theta-pi/2)<1.e-13:t=0.
        else:
            # This formula for the difference avoids cancellation near the turning point.
            def difference(v):
                r=self.r
                da=(1-r)**2+4*r*np.sin(v)**2
                db=(1-r)**2+4*r*np.sin(v+theta)**2
                return np.sum(r*((1+r*r)*np.cos(2*v+theta)-2*r*np.cos(theta))/(da*db))
            t=brentq(difference,0.,pi/2-theta,xtol=1.e-16,rtol=1.e-15)
        dp=self.der(t);dm=self.der(t+theta)
        return self.value(t),-dp*dm/((dp-dm)*np.sin(theta))

def map_from_b(b):
    h=brentq(lambda h: Uniformizer(h).b-b,.1/(1+b),max(4.,np.log(3./b)+1),xtol=3.e-16,rtol=1.e-15)
    return Uniformizer(h)
def from_map(F,m=128,jmax=50):
    th=pi*(np.arange(m)+.5)/m
    t=np.cos(th)
    x,dx=np.array([F.chi(z) for z in th]).T
    d=x[:,None]-x;dt=t[:,None]-t
    div=np.divide(d,dt,out=np.diag(dx.copy()),where=dt!=0)
    W=np.log(div)-.5*np.log1p(d*d)
    row=np.max(abs(W.mean(axis=0)-(np.log(2.)-F.h)))
    cos=np.cos(np.arange(1,jmax+1)[:,None]*th)
    B=cos*np.sqrt(np.arange(1,jmax+1))[:,None]
    M=(2./m**2)*B@W@B.T
    M=(M+M.T)/2
    lam=eigvalsh(M)
    assert lam[-1]<1
    return dict(row=row,ls=np.log1p(-lam).sum(),eigen=lam,M=M)

def graded(x,w,c,rank,log_weights=None):
    """Rank-one Cauchy Schur updates with logarithms to avoid tiny columns."""
    logd=np.log(w/c) if log_weights is None else log_weights-np.log(c); phase=np.ones_like(x,complex)
    cols=[];scales=[]
    for j in range(rank):
        i=np.argmax(logd)
        t=(x-x[i])/c
        pivot=logd[i]
        if not np.isfinite(pivot):break
        col=np.exp(.5*(logd-pivot))*phase/(1+1j*t)
        norm=np.linalg.norm(col);cols.append(col/norm);scales.append(pivot+2*np.log(norm))
        u=1j*t/(1+1j*t)
        a=abs(u); phase*=np.divide(u,a,out=np.zeros_like(u),where=a>0)
        with np.errstate(divide='ignore'):logd+=2*np.log(a)
    return np.column_stack(cols),np.array(scales),logsumexp(logd)
def tilted(Y,scales,level,kmax):
    """Return log e_j(A) by the exact tilted Bernoulli distribution at z=exp(level)."""
    rho=scales+level; factor=expit(rho);Q=Y*np.sqrt(factor)
    D=1/(1+np.exp(np.minimum(706.,rho)))
    S=Q.conj().T@Q
    M=S+np.diag(D)
    L=cholesky(M,lower=True,check_finite=False)
    logZ=np.logaddexp(0.,rho).sum()+2*np.log(L.diagonal().real).sum()
    if rho.max()<40:
        lam=eigvalsh(S,M,check_finite=False)
    else:
        # Triangular solve for the normalized matrix. The cutoff near 0 and 1 affects only
        # probabilities many standard deviations away from the chosen saddle.
        H=solve_triangular(L,Q.conj().T,lower=True,check_finite=False)
        lam=eigvalsh(H@H.conj().T,check_finite=False)
    if lam.min()<-1.e-7 or lam.max()>1+1.e-7:raise ArithmeticError((lam.min(),lam.max()))
    lam=np.clip(lam,0.,1.)
    probs=np.zeros(kmax+1)
    probs[0]=1
    for p in lam:
        probs[1:]=probs[1:]*(1-p)+probs[:-1]*p;probs[0]*=1-p
    with np.errstate(divide='ignore'):return np.log(probs)+logZ-level*np.arange(kmax+1),lam.sum(),logZ,probs
def ground_scan(c,kvals,m=300,rank=None,map_m=108,verbose=False):
    g=ground(c,1.,m)
    x,w,q=g['x'],g['w'],g['q']
    F=map_from_b(q/c); h=F.h
    M=from_map(F,map_m,min(42,map_m//2))
    logd=2*np.log(cholesky(np.eye(m)-kernel(x[:,None]-x,c)*np.sqrt(w[:,None]*w),lower=True).diagonal()).sum()
    Y,sc,rem=graded(x,w,c,min(m,max(kvals)+max(12,int(28/h))) if rank is None else rank)
    const=log(CL)-.5*M['ls']
    if verbose: print('c=',c,'b=',q/c,'h=',h,'M',M['ls'],'D0',logd,'logC',const,'map err',M['row'],'rank',len(sc),'tail log',rem,'Gr cond',np.linalg.cond(Y.conj().T@Y))
    out=[]
    for k in kvals:
        loga,mean,logZ,p=tilted(Y,sc,2*h*k,k+1)
        err=loga[k]+h*k*k+.25*log(k)-const
        logg=2*gammaln(k+1)+k*log(c)-logd+loga[k]
        if verbose:
            print('%4d %.12f %.12f  err=%+.9g scaled=%+.9g saddle=%.5f prob=%.6f margin=%.4f'%(k,logg,loga[k],err,err*k*k,mean,p[k],-rem-2*h*k))
        out.append(dict(c=c,k=k,nodes=m,rank=len(sc),Q=q,b=q/c,h=h,logD0=logd,logdet_I_minus_M=M['ls'],map_error=M['row'],logC=const,log_ek_A=loga[k],log_g_transfer=logg,log_asymptotic=logg-err,log_residual=err,k2_residual=err*k*k,tilted_mean=mean,tilted_probability=p[k],log_tail_at_saddle=rem+2*h*k))
    return out
if __name__=='__main__':
    for c in [.5,2.,5.,30.]:
        ground_scan(c,[4,8,12,16,24,32,48,64,96],m=320,verbose=True)