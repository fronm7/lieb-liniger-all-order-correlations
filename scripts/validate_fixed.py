"""Regenerate the small- and fixed-order tables. No external datasets."""
from gas import *
from spectrum import spectrum
from scipy.special import jn_zeros
from itertools import combinations
from time import perf_counter

def relative(y,x):
    return abs(y-x)/max(abs(x),1.e-290)
def check_thermal():
    therm=[];size=[];pred=[];refine=[]
    for c,rad in [(.5,32.),(2.,100.),(5.,300.)]:
        print('fixed order',c,flush=True)
        g,a,Fn,Fnn,B2,B4,FD=predict(c,5,rad,nt=40,m=98)
        a_sp=spectrum(g,5)
        nlog=abs(a[1]-1)
        assert nlog<2.e-8
        csize=-g['K']*Fnn/12
        # independent verification of derivative at fixed c, using the spectral solution
        step=.0025
        FD2=(-30)*a_sp
        for offset,wgt in [(-2,-1),(-1,16),(1,16),(2,-1)]:
            FD2+=wgt*spectrum(ground(c,1.+offset*step,98),5)
        FD2/=12*step**2
        for k in range(2,6):
            pred.append(dict(c=c,k=k,Q=g['q'],K=g['K'],sound=g['vs'],ground=a_sp[k],curvature=Fnn[k],
                  fd_curvature=FD2[k],fd_relative_error=relative(FD2[k],Fnn[k]),B2=B2[k],B4=B4[k],size2=csize[k],
                  contour_ground_relative_error=relative(a[k],a_sp[k])))
        allT=[.12,.06,.03,.015,.0075]
        for t in allT:
            state=thermal(g,t,mp=20);v=spectrum(state,5,full=True)
            naive=bp(state,5)
            if t in [.03,.12]:
                state_R=thermal(g,t,mp=27,cut=82.)
                v_R=spectrum(state_R,5,tol=1.e-37)
                for k in range(2,6):
                    refine.append(dict(c=c,T=t,k=k,default=v['C'][k],refined=v_R[k],relative_change=relative(v['C'][k],v_R[k]),
                                 density_error=abs(v['trace_err']),YY_residual=state['residual']))
            for k in range(2,6):
                a2=(v['C'][k]-a_sp[k])/t**2
                a4=(a2-B2[k])/t**2
                r=relative(a2,B2[k]);rr=relative(a4,B4[k])
                therm.append(dict(c=c,k=k,T=t,C=v['C'][k],ground=a_sp[k],B2=B2[k],measured_B2=a2,B2_relative_error=r,
                           B4=B4[k],measured_B4=a4,B4_relative_error=rr,BP64=naive[k],mu=state['mu'],YY_residual=state['residual'],
                           tail_e_over_T=state['tail_eT'],rank=v['rank'],trace_error=v['trace_err'],log_product_error=v['check']))
        for L in [20,40,80,160,320]:
            state=ring(g,L)
            v=spectrum(state,5,full=True)
            for k in range(2,6):
                a2=(v['C'][k]-a_sp[k])*L**2
                size.append(dict(c=c,k=k,L=L,C=v['C'][k],ground=a_sp[k],prediction=csize[k],
                      measured=a2,relative_error=relative(a2,csize[k]),bethe_residual=state['residual']))
    for name,s in [('coefficients',pred),('thermal',therm),('ring',size),('mesh',refine)]: save_csv(name+'.csv',s)
    print('numerical consistency for independent methods',flush=True)
    for arr,col in [(pred,'fd_relative_error'),(refine,'relative_change'),(refine,'YY_residual'),(refine,'density_error')]:
        print(col,'max',max(v[col] for v in arr))
    for arr,lab,field,values in [(therm,'T','B2_relative_error',allT),(therm,'T','B4_relative_error',allT),(size,'L','relative_error',[20,40,80,160,320])]:
        print(field,[(value,float(max(v[field] for v in arr if v[lab]==value))) for value in values])
    assert max(v['fd_relative_error'] for v in pred)<1.e-6
    assert max(v['relative_change'] for v in refine)<1.e-10
    assert max(v['B2_relative_error'] for v in therm if v['T']==.015)<6.e-4
    assert max(v['B4_relative_error'] for v in therm if v['T']==.015)<.02
    assert max(v['relative_error'] for v in size if v['L']==320)<2.e-4

def marked_sum(x,w,c,kmax):
    # finite sum with ordered Vandermonde and dressed monomials
    P=kernel(x[:,None]-x,c)*w
    V=x[:,None]**np.arange(kmax)
    H=solve(np.eye(len(x))-P,V)
    out=np.zeros((kmax+1,3));out[0,0]=1.
    for l in range(1,kmax+1):
        idx=np.array(list(combinations(range(len(x)),l)))
        xp=x[idx];d=xp[:,:,None]-xp[:,None,:]
        ij=np.tril_indices(l,-1)
        diff=d[:,ij[0],ij[1]]
        factor=np.prod(diff/(diff*diff+c*c),axis=1)
        v=factorial(l)**2*np.prod(w[idx],axis=1)*factor*np.linalg.det(H[idx,:l])
        out[l]=np.array([v.sum(),v@xp.sum(axis=1),v@(xp**2).sum(axis=1)])
    return out

def check_markers():
    rows=[]
    for c,m in [(1.2,24),(2.,25)]:
        z,w=roots_legendre(m); x=2.2*z+.32
        w=2.2*w*(.51+.35*np.sin(x)+.05*z)/(2*pi)
        s=dict(x=x,w=w,c=c)
        A=contour(s,5,15.,44,True)
        B=marked_sum(x,w,c,5)
        for k in range(1,6):
            for r in range(3):
                rows.append(dict(c=c,m=m,k=k,insertion=r,direct=B[k,r],generated=A[k,r],
                            relative_error=relative(A[k,r],B[k,r])))
        # independent Hellmann--Feynman check of the two-body contact on a finite ring
        length=18
        N=18;step=.0005
        def energy(z):
            temp=ring(ground(z),N)
            return (temp['x']**2).sum()/length
        fd=(energy(c-2*step)-8*energy(c-step)+8*energy(c+step)-energy(c+2*step))/(12*step)
        actual=spectrum(ring(ground(c),N),2)[2]
        print('ring HF',c,fd,actual,relative(fd,actual),flush=True)
        assert relative(fd,actual)<2.e-9
    save_csv('insertions.csv',rows)
    print('marked sum relative maximum',max(v['relative_error'] for v in rows))
    assert max(v['relative_error'] for v in rows)<2.e-7
def check_weak():
    rows=[]
    for c in [.1,.03,.01,.003,.001,.0003,.0001]:
        m=int( max(100,np.ceil(10./np.sqrt(c))))
        g=ground(c,1.,m)
        p=spectrum(g,5,tol=1.e-15,limit=1.e-11,full=True)
        for k in range(2,6):
            est=(1-p['C'][k])/np.sqrt(c)
            pred=k*(k-1)/pi
            rows.append(dict(c=c,k=k,m=m,C=p['C'][k],prediction=pred,measured=est,
                             relative_error=relative(est,pred),trace_error=p['trace_err']))
        print('weak coupling',c,m,p['rank'],abs(p['trace_err']),rows[-1]['relative_error'],flush=True)
        save_csv('weak.csv',rows)
if __name__=='__main__':
    check_thermal()
    check_markers()