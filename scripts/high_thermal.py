"""High-order numerical tests, including a physical fixed-density TBA solve.
No high-order asymptotic formula is used to calculate a coefficient.
The estimates of quadrature and rounding errors are empirical.
"""
from ground_large import *
from crossover import Crossover
from scipy.special import logsumexp
from functools import lru_cache
from time import perf_counter
import sys
a=(3*pi/2)**(1/3)
E0=3*a*a/5; Dstar=a**4/(2*pi*pi); E2=1/12-1/(4*pi*pi)

def logD0(x,w,c):
    B=kernel(x[:,None]-x,c)*np.sqrt(w[:,None]*w)
    return 2*np.sum(np.log(cholesky(np.eye(len(x))-B,lower=True,check_finite=False).diagonal()))

def mesh_thermal(g,t,k,fine=0):
    c=g['c'];q=g['q'];v=g['slope']
    state=thermal(g,t,mp=19+fine*6,cut=72.+fine*10)
    H=map_from_b(q/c).h
    cap=np.sqrt(q*q+max(0.,state['mu'])+(max(60,2.1*k*H)+80+40*fine)*t)
    h=t/v
    # Use both fixed-p and thermal boundary panels, so a finite number of
    # boundary-layer points can be resolved when T = t/k^2.
    if k*t/c**2<8:
        zs=[-64,-32,-16,-8,-4,0,4,8,16,32,64,128,256,512,1024,2048]
        edges=sorted(set([0.,cap]+[q+z*h for z in zs if 0<q+z*h<cap]))
        weights=[]
        for aa,bb in zip(edges,edges[1:]):
            mm=max(18+6*fine,int((1.5+.5*fine)*k*(bb-aa)/q),int((bb-aa)*15/c))
            r,w=roots_legendre(mm)
            weights.append(((aa+bb)/2+r*(bb-aa)/2,w*(bb-aa)/(4*pi)))
        x,w=[np.concatenate(z) for z in zip(*weights)]
    else:
        n=max(130,int((1.35+.45*fine)*k),int((12+5*fine)*cap/c))
        r,w=roots_legendre(n)
        x=cap*(r+1)/2; w=w*cap/(4*pi)
    x=np.r_[-x[::-1],x];w=np.r_[w[::-1],w]
    e=x*x-state['mu']-kernel(x[:,None]-state['x'],c)@state['pressure_weights']
    lw=np.log(w)-np.logaddexp(0.,e/t)
    return dict(x=x,w=np.exp(lw),lw=lw,mu=state['mu'],logD=logD0(state['x'],state['w'],c),c=c,
           beta_tail=e[-1]/t,residual=state['residual'],cap=cap)
def mesh_ground(g,k,fine=0):
    n=max(120,(3+fine)*k)
    r,w=roots_legendre(n);x=r*g['q'];w=w*g['q']/(2*pi)
    return dict(x=x,w=w,lw=np.log(w),mu=g['mu'],logD=logD0(g['x'],g['w'],g['c']),c=g['c'])

def high_coeff(state,kvals,extra=60,level_offset=0.):
    c=state['c'];x=state['x'];w=state['w']
    maxk=max(kvals)
    rank=min(len(x),maxk+extra)
    Y,sc,rem=graded(x,w,c,rank,log_weights=state['lw'])
    eta=np.max(kernel(x[:,None]-x,c)@w)
    out=[]
    for k in kvals:
        level=-(sc[k-1]+sc[k])/2+level_offset
        vals,mean,Z,pmf=tilted(Y,sc,level,k+1)
        if pmf[k]<.015:
            level+=(k-mean)*max(.1,min(3.,(sc[max(k-5,0)]-sc[k+2])/7))
            vals,mean,Z,pmf=tilted(Y,sc,level,k+1)
        if not (pmf[k]>1.e-5 and rem+level<-15):
            raise ValueError(('tilt or rank problems',k,level,pmf[k],rem+level))
        logg=2*gammaln(k+1)+k*np.log(c)+vals[k]-state['logD']
        logbound=np.log((2+eta)/(1-eta**2)*(k+1))+vals[k+1]-vals[k]
        out.append(dict(k=k,nodes=len(x),rank=len(sc),eta=eta,mu=state['mu'],logD0=state['logD'],
           log_g_transfer=logg,log_transfer_bound=logbound,log_tail=rem+level,log_tilt=level,
           prob=pmf[k],mean=mean))
    return out
def edge_table(c=2.,ts=(2.,5.,10.,20.),ks=(12,20,32,56,96),fine=0,verbose=False):
    g=ground(c,m=130)
    cr=Crossover(c)
    base=high_coeff(mesh_ground(g,max(ks),fine),ks)
    out=[]
    for j,k in enumerate(ks):
        for t in ts:
            T=t/k**2
            f=mesh_thermal(g,T,k,fine)
            z=high_coeff(f,[k],extra=54+fine*12,level_offset=fine*.47)[0]
            d=z['log_g_transfer']-base[j]['log_g_transfer']
            expect=cr.S2*t*t
            if verbose: print('edge',k,t,'log ratio %.10g predicted %.10g relative discrepancy %+.5g'%(d,expect,d/expect-1.),'logtail',z['log_tail'],'transfer',z['log_transfer_bound'],flush=True)
            out.append(dict(c=c,T=T,t=t,log_ratio=d,limit=expect,relative_error=d/expect-1.,ground=base[j]['log_g_transfer'],**z))
    return out
def thermal_table(c=2.,T=1.,ks=(12,24,48,96,192,320),fine=0,verbose=False):
    g=ground(c,m=134)
    f=mesh_thermal(g,T,max(ks),fine)
    h=high_coeff(f,ks,extra=92+fine*18,level_offset=fine*.47)
    out=[]
    for z in h:
        k=z['k'];ep=(c*c/(k*T))**(1/3)
        S1=k*k*ep*E0; S2=-k*k*ep**2*Dstar; S3=-2*k*np.log(k)
        coeff=2-np.log(c)-f['mu']/T+E2*c*c/T
        S4=k*coeff
        val=-z['log_g_transfer'];pred=S1+S2+S3+S4
        rem=(val-(S1+S2+S3))/k
        if verbose:print('thermal',k,c,T,'-log g %.10g residue/k %.8g expected %.8g diff %.7g cond-log %.4g'%(val,rem,coeff,rem-coeff,z['log_tail']),flush=True)
        out.append(dict(c=c,T=T,eps=ep,leading=S1,second=S2,klogk=S3,linear=S4,linear_coeff=coeff,prediction=pred,
             measured_coeff=rem,linear_diff=rem-coeff,YY_residual=f['residual'],**z))
    return out
if __name__=='__main__':
    print('starting',flush=True)
    a1=edge_table(verbose=True)
    save_csv('edge_example.csv',a1)
    a2=thermal_table(verbose=True,fine=3)
    save_csv('gaussian_example.csv',a2)