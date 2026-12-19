"""Checks for the algebraic-tail theorem and the strong condensate quench.
No log-g asymptotics are used in evaluating the finite sums."""
from gas import *
from scipy.special import logsumexp
from fractions import Fraction as Fr
from scipy.linalg import eigvalsh
from ground_large import log_es
import sys
def check_binomial():
    A=[Fr(1)]; B=[Fr(1)]
    for j in range(1,66):
        A.append(A[-1]/(j*(j-Fr(1,2))*(j+Fr(1,2))*j))
        B.append(B[-1]/((j+Fr(1,2))*j*(j+1)*(j+Fr(1,2))))
        assert A[j]==Fr(16**j,factorial(2*j)*factorial(2*j+1))
        assert B[j]==Fr(2*16**j,factorial(2*j+1)*factorial(2*j+2))
    for m in range(66):
        val=sum((1+2*m-4*j)*A[j]*B[m-j] for j in range(m+1))
        assert val==Fr((-16)**m,factorial(2*m+1)*factorial(m+1)**2)
    print('PASS 66 exact Frobenius boundary coefficients',flush=True)

def filling(x,tau):
    """Eq. (28), positive series, for x = rapidity/c."""
    b=tau*tau/(x*x*(x*x+.25));a=b.copy()
    for j in range(1,500):
        b=b*((2*j+2)*(2*j+1)/(j*(j+2)))*tau/(x*x+((j+1)/2)**2)
        a+=b
        if np.max(b/a)<1.e-16:break
    else:raise ValueError
    return a/(1+a)

def quench_matrix(tau,step,bound,kmax,correct_tail=True):
    """Quadrature in units of c, with clustered inner nodes for the narrow peak.
    The far positive trace tail is retained to first order in individual occupations.
    """
    xs=[];ws=[];u=min(.5,2.*tau)
    lo=0.
    a,b=roots_legendre(13)
    while lo<1.-1.e-14:
        hi=min(u,1.)
        xs.append((lo+hi)/2+a*(hi-lo)/2);ws.append(b*(hi-lo)/(4*pi))
        lo=hi;u*=2
    # Composite Gauss, up to width of one scattering length per panel for the finer rules.
    l,r=roots_legendre(6)
    panels=int(np.ceil((bound-1)/(6*step)))
    panel=(bound-1)/panels
    shift=1+panel*(np.arange(panels)+.5)
    xs.append((shift[:,None]+panel*l/2).ravel())
    ws.append(np.tile(r*panel/(4*pi),panels))
    x=np.concatenate(xs);w=np.concatenate(ws)
    x=np.r_[-x[::-1],x];w=np.r_[w[::-1],w]*filling(x,tau)
    # Hermitian Cauchy kernel.
    a0=np.sqrt(w)
    K=1/(1+1j*(x[:,None]-x))
    K*=a0[:,None];K*=a0
    spec=eigvalsh(K,check_finite=False,overwrite_a=True)
    spec=spec[spec>0][::-1]
    vals=log_es(spec,kmax+1)
    R=kernel(x[:,None]-x,1.)*a0[:,None]*a0
    n0=a0@solve(np.eye(len(x))-R,a0,assume_a='pos')
    logD=2*np.log(np.diag(np.linalg.cholesky(np.eye(len(x))-R))).sum()
    eta=max(kernel(x[:,None]-x,1.)@w)
    # Poisson approximation for missing dilute exterior, for diagnostic use
    if correct_tail:
        a,b=roots_legendre(50)
        t=(1+a)/2
        tail=(b@ (filling(bound/t,tau)*bound/t**2))/(2*pi)
        up=vals.copy()
        for k in range(1,kmax+2):
            up[k]=logsumexp([vals[k-j]+j*np.log(tail)-lg(j+1) for j in range(k+1)])
        vals=up
    rows=[]
    for k in ([2,3,4,5,6,8,12,16,24,32,48,64,80,96,128,160,192,256] if kmax>12 else range(2,kmax+1)):
        if k>kmax:break
        logg=2*lg(k+1)-k*np.log(tau)+vals[k]-logD
        qratio=k*k*(k+1)**2*np.exp(vals[k+1]-vals[k])/tau
        bounderr=(k+1)*np.exp(vals[k+1]-vals[k])*(2+eta)/(1-eta*eta)
        bounderr2=(k+2)*np.exp(vals[k+2]-vals[k+1])*(2+eta)/(1-eta*eta) if k<kmax else None
        strong=(k-1)*np.log(16*tau)-lg(2*k)
        rows.append(dict(gamma=1/tau,k=k,nodes=len(x),x_max=bound,step=step,logD0=logD,
                        density_rel_error=n0/tau-1,log_g_transfer=logg,strong_log=strong,
                        ratio_to_strong=np.exp(logg-strong),k2_ratio=qratio,quench_limit=4*tau,
                        scaled_ratio=qratio/(4*tau),transfer_error_bound=bounderr,
                        next_transfer_error_bound=bounderr2))
    return rows
from math import lgamma as lg
def run_quench():
    check_binomial()
    rows=[];strong=[]
    for t in [1/50.,1/200.,1/800.,1/3200.]:
        a=quench_matrix(t,.16,30.,8);b=quench_matrix(t,.10,55.,8)
        for u,w in zip(a,b):
            w['coarse_fine_log_difference']=abs(u['log_g_transfer']-w['log_g_transfer'])
            strong.append(w)
        print('strong quench',t,[(p['k'],round(p['ratio_to_strong'],7)) for p in b if p['k']<=5],
              'grid change',strong[-1]['coarse_fine_log_difference'],flush=True)
        save_csv('quench_strong.csv',strong)
    for t in [1.,.5,.1]:
        a=quench_matrix(t,.145,123.,96);b=quench_matrix(t,.11,160.,96)
        for u,w in zip(a,b):
            w['coarse_fine_ratio_difference']=abs(u['scaled_ratio']-w['scaled_ratio'])
            rows.append(w)
        print('quench',t,'scaled ratios',[(p['k'],round(p['scaled_ratio'],6)) for p in b if p['k']>=24],
              'density',b[0]['density_rel_error'],'grid variation',rows[-1]['coarse_fine_ratio_difference'],flush=True)
        save_csv('quench_order.csv',rows)
if __name__=='__main__':run_quench()