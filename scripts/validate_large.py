"""Regenerate all large-order CSV files and perform independent refinements."""
from high_thermal import *
from time import perf_counter
from scipy.integrate import quad
from scipy.special import gammaln
import argparse

def ground_check():
    ks=[4,8,12,16,24,32,48,64,96]
    rows=[];errs=[]
    for c in [.5,2.,5.,30.]:
        a=ground_scan(c,ks,m=320,map_m=112);b=ground_scan(c,ks,m=448,map_m=170)
        g=ground(c,1.,144);f=map_from_b(g['q']/c)
        M=from_map(f,176,64)
        y=high_coeff(mesh_ground(g,max(ks),fine=2),ks,extra=85,level_offset=.37)
        for aa,bb,z in zip(a,b,y):
            aa.update(log_mesh_error=abs(aa['log_g_transfer']-bb['log_g_transfer']),
                transfer_bound_log=z['log_transfer_bound'],
                log_integration_error=abs(aa['log_g_transfer']-z['log_g_transfer']),
                constant_mesh_error=.5*abs(aa['logdet_I_minus_M']-M['ls']))
            rows.append(aa)
        print('ground',c,'h',a[-1]['h'],'scaled residue at k=96',a[-1]['k2_residual'],flush=True)
    save_csv('ground_large.csv',rows)
    for col in ['log_mesh_error','log_integration_error','constant_mesh_error','map_error']:
        v=max(z[col] for z in rows)
        print('max',col,v)
        assert v<2.e-8
    return rows
def crossover_check():
    rows=[];obs=[]
    for c in [.5,2.,5.]:
        cr=Crossover(c,points=92);cr2=Crossover(c,m=88,points=144)
        print('crossover',c,cr.h0,cr.S2,flush=True)
        ss=np.r_[0.,np.geomspace(.01,1000.,56),[.03,.1,.3,1.,3.,10.,30.,100.,300.]]
        prev=cr.h0+1
        for s in sorted(set(ss)):
            h=cr.h(s);z=cr.rate(s)
            z2=cr2.rate(s)
            ep=(c*c/s)**(1/3) if s else 0.
            asym=E0*ep-Dstar*ep**2+(E2*c*c-cr.nu)/s if s else np.nan
            rows.append(dict(c=c,s=s,h=h,J=z,J_refined=z2,B=cr.B(h),Q=cr.Q,h0=cr.h0,v=cr.g['slope'],
                Bp=cr.Bp,small_coeff=cr.S2,small_approx=cr.h0-cr.S2*s*s,
                large_approx=asym,quadrature_diff=abs(z-z2),
                scalar_residual=abs(cr.avg(h)[1]+2*s),T0_chemical=cr.nu))
            assert z<prev
            prev=z
        for s in ([.3,3.,30.] if c==2. else [3.]):
            obs.extend(cr.obstacle_check(s))
        print('  largest obstacle error so far',max(abs(z['difference']) for z in obs if z['relative_position']<=1.),flush=True)
        save_csv('crossover.csv',rows);save_csv('obstacle.csv',obs)
    print('max scalar discrepancy',max(z['scalar_residual'] for z in rows),'mesh discrepancy',max(z['quadrature_diff'] for z in rows))
    assert max(abs(z['difference']) for z in obs if z['relative_position']<=1.)<2.e-9
    assert min(z['difference'] for z in obs if z['relative_position']>1.)>0.
    assert max(z['quadrature_diff'] for z in rows)<1.e-8

def physical_check():
    ax=edge_table(fine=0);bx=edge_table(fine=1)
    for r,s in zip(ax,bx):r.update(refined_log_ratio=s['log_ratio'],mesh_abs_change=abs(r['log_ratio']-s['log_ratio']))
    save_csv('edge.csv',ax)
    print('max edge log-ratio mesh change',max(v['mesh_abs_change'] for v in ax),flush=True)
    assert max(v['mesh_abs_change'] for v in ax)<1.e-6
    rows=[]
    for c,T in [(2.,1.),(1.,1.),(3.,.75)]:
        ks=(12,24,48,96,144,192,256,320)
        default=thermal_table(c,T,ks,fine=0,verbose=False)
        ref1=thermal_table(c,T,ks,fine=2,verbose=False)
        ref2=thermal_table(c,T,ks,fine=3,verbose=False)
        for z,x,y in zip(ref2,ref1,default):
            z.update(coarse_transfer=y['log_g_transfer'],mid_transfer=x['log_g_transfer'],
                     coarse_nodes=y['nodes'],mid_nodes=x['nodes'],
                     log_coarse_change=abs(z['log_g_transfer']-y['log_g_transfer']),
                     log_mid_change=abs(z['log_g_transfer']-x['log_g_transfer']))
            rows.append(z)
        save_csv('gaussian.csv',rows)
        print('thermal',c,T,'diff at 320',rows[-1]['linear_diff'],'coarse & refined mesh errors',
                      rows[-1]['log_coarse_change'],rows[-1]['log_mid_change'],flush=True)
    assert max(v['log_mid_change'] for v in rows)<2.e-5
def finite_cross_check():
    c=2.;cr=Crossover(c,points=70)
    g=ground(c,1.,130);rows=[]
    for k in [16,32,64,96]:
        for s in [.5,3.,10.,30.,100.]:
            t=s/k
            fina=[]
            for fine in (2,3):
                q=mesh_thermal(g,t,k,fine=fine)
                vals=high_coeff(q,[k],extra=55+fine*14,level_offset=.32*fine)
                fina.append(vals[0])
            y=fina[1];v=y['log_g_transfer']
            raw=-v/k**2
            improved=(2*gammaln(k+1)+k*log(c)-v)/k**2
            rows.append(dict(c=c,s=s,T=t,k=k,rate=cr.rate(s),raw=raw,normalized=improved,
                        log_g=v,mesh_change=abs(fina[0]['log_g_transfer']-v),log_bound=y['log_transfer_bound']))
        print('finite cross',k,'max log mesh err',max(z['mesh_change'] for z in rows[-5:]),flush=True)
        save_csv('finite_crossover.csv',rows)
    assert max(v['mesh_change'] for v in rows)<1.e-5

if __name__=='__main__':
    methods={'ground':ground_check,'crossover':crossover_check,'thermal':physical_check,'finite':finite_cross_check}
    args=sys.argv[1:] or list(methods)
    for task in args:
        start=perf_counter();methods[task]();print(task,'complete in',round(perf_counter()-start,2),'seconds',flush=True)