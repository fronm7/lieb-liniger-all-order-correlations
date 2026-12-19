"""Crossover by a scalar solve and an independent Euler-potential check.
Units hbar=2m=kB=1 throughout. The dressed energy includes the occupied-interval term."""
from ground_large import Uniformizer,map_from_b
from gas import *
from functools import lru_cache
from scipy.integrate import quad

class Crossover:
    def __init__(self,c,n=1.,m=112,points=76):
        self.g=ground(c,n,m)
        self.c=c
        self.Q=self.g['q'];self.nu=self.g['mu']
        self.x=self.g['x']; self.we=self.g['w']*self.g['e']
        self.xx,self.ww=roots_legendre(points)
        self.h0=map_from_b(self.Q/c).h
        self.Bp=self.Xh(self.h0,np.array([map_from_b(self.Q/c).vm]))[1][0]
        self.S2=pi*pi/(12*self.g['slope']**2*self.Bp**2)
        assert abs(self.energy(np.array([self.Q]))[0][0])<1.e-12
    def energy(self,p):
        c=self.c;d=p[:,None]-self.x
        phi=kernel(d,c)
        return p*p-self.nu+phi@self.we,2*p+(-d/c*phi*phi)@self.we
    def Xh(self,h,u):
        u=np.asarray(u)
        j=np.arange(1,int(43/h)+3,2)[:,None];r=np.exp(-j*h)
        den=(1-r)**2+4*r*np.sin(u)**2
        y=2*r*np.sin(2*u)/den
        return self.c*np.sum(y,axis=0), -self.c*np.sum(y*j*(1-r*r)/den,axis=0)
    @lru_cache(maxsize=8192)
    def avg(self,h):
        if h>=self.h0-2.e-16: return 0.,0.
        F=Uniformizer(h);q=self.Q/self.c
        if F.b<=q+5.e-16:return 0.,0.
        a=brentq(lambda z:F.value(z)-q,0.,F.vm,xtol=2.e-16)
        b=brentq(lambda z:F.value(z)-q,F.vm,pi/2,xtol=2.e-16)
        u=(a+b)/2+self.xx*(b-a)/2
        p,dp=self.Xh(h,u)
        e,de=self.energy(p)
        return float(self.ww@e*(b-a)/pi),float(self.ww@(dp*de)*(b-a)/pi)
    @lru_cache(maxsize=4096)
    def h(self,s):
        if s==0:return self.h0
        lo=self.h0/2
        while self.avg(lo)[1]>-2*s:lo/=2
        return brentq(lambda z:self.avg(z)[1]+2*s,lo,self.h0,xtol=4.e-16,rtol=1.e-15)
    def rate(self,s):
        if s==0:return self.h0
        h=self.h(s)
        d=(self.h0-h)/2
        val=sum(w*self.avg(h+d*(1+x))[1]**2 for x,w in zip(self.xx,self.ww))*d
        return h+self.avg(h)[0]/s-val/(4*s*s)
    def rule(self,s,checkpts=19):
        # Second expression, independent integration variable.
        z,w=roots_legendre(checkpts)
        return sum(ww*(1-xi)*self.h(s*(xi+1)/2)/2 for xi,ww in zip(z,w))
    def B(self,h):return self.c*Uniformizer(h).b
    def potential(self,h,p):
        # Harmonic potential for p outside a conductor using a real quadrature.
        F=Uniformizer(h)
        if p<=self.c*F.b*(1+2.e-14):return 2*h
        def value(z):
            x=self.c*F.value(z)
            return (np.log1p((self.c/(p-x))**2)+np.log1p((self.c/(p+x))**2))/pi
        return quad(value,0,pi/2,points=[F.vm],epsabs=1.e-11,epsrel=1.e-11,limit=150)[0]
    def obstacle_check(self,s,ratios=(0.,.2,.5,.8,1.,1.5)):
        h=self.h(s)
        target=2*s*h+self.avg(h)[0];b=self.B(h)
        rows=[]
        for ratio in ratios:
            p=self.Q+ratio*(b-self.Q)
            W=max(0,self.energy(np.array([p]))[0][0])
            hp=map_from_b(p/self.c).h
            z0=max(h,hp)
            part=0.
            if z0>h:
                part=2*s*h+self.avg(h)[0]-(2*(-self.avg(z0)[1]/2)*z0+self.avg(z0)[0])
            # For t below s_p, the potential is exterior. Use t directly with
            # t=t_end*(1-u^2) to remove its square-root edge singularity.
            end=s if ratio>=1 else (-self.avg(hp)[1]/2 if ratio>0 else 0.)
            if ratio==0:part=target
            u=(self.xx+1)/2
            if end>0:
                part+=end*sum(w*z*self.potential(self.h(end*(1-z*z)),p) for w,z in zip(self.ww,u))
            rows.append(dict(c=self.c,s=s,point=p,relative_position=ratio,upper_edge=b,
                     field=W,potential=part,constant=target,difference=W+part-target))
        return rows
if __name__=='__main__':
    g=Crossover(2.,points=48)
    print('Q, chemical potential, h0, slope B, S2',g.Q,g.nu,g.h0,g.Bp,g.S2)
    for s in [.01,.03,.1,.3,1.,3.,10.,30.,100.,300.,1000.]:
        h=g.h(s);rate=g.rate(s);two=g.rule(s,44)
        print(s,'h=%.12g J=%.12g diff=%.3g slope=%.10g'%(h,rate,rate-two,(g.h0-rate)/s**2),flush=True)
    for x in g.obstacle_check(3):print(x)