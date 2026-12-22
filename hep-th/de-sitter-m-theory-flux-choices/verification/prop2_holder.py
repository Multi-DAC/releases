"""Proposition 2: the Hoelder bound on Phi for the tilts 5/6 and 11/6 (p3' = 20/3, 44/3), and the bound with shears: (x+y)^2 >= (1-h)x^2 - (1/h-1)y^2 with x=F(j+c), y=W d_w j_s gives D(U,V,F,W,Z;d_w) <= D(U,V,F',W',Z;0), F'^2=(1-h)F^2, W'^2=(1-(1/h-1)d_w^2)W^2.
So Phi(d_w) <= PhiH (1-h)^(-31/26) (1-(1/h-1)d_w^2)^(-15/26), PhiH the Hoelder bound at zero shears. Own quadrature, no import from vref.py."""
import sys, numpy as np
from math import gamma, pi, log10
from scipy.optimize import minimize_scalar
q=(2*pi)**3; k2=(2*pi)**8/2; a=np.array([44,16,31,15,37])/13; p=np.array([3,18,4,9,4.]); PRE=256*k2/(2*pi**5.5)
def th(y,c):
    y=np.asarray(y,float); c=c-np.round(c); j=np.arange(-6,7); s=np.exp(-np.minimum(y[...,None]*(j+np.asarray(c)[...,None])**2,700)).sum(-1); m=np.arange(1,7)
    d=np.sqrt(pi/np.maximum(y,1e-300))*(1+2*(np.exp(-np.minimum(pi**2*m**2/np.maximum(y[...,None],1e-300),700))*np.cos(2*pi*m*np.asarray(c)[...,None])).sum(-1)); return np.where(y>1.5,s,d)
Y=np.linspace(-60,9,40001); dY=Y[1]-Y[0]; y=np.exp(Y); nrm=lambda f,al,pp:(dY*((y**(al/2)*f)**pp).sum())**(1/pp); o=lambda c:np.full_like(y,c)
def holder(tilt):
    A=nrm(th(y,o(.5)),a[0],p[0])*nrm(th(y,o(.5)),a[1],p[1])*nrm(th(y,o(.5)),a[4],p[4]); return PRE*A*sum(nrm(th(y,o(.5-tilt*(j+.5))),a[2],p[2])*nrm(th(36*y,o((j+.5)/6)),a[3],p[3]) for j in range(6))
low=lambda Ph:log10(32*q*k2)-13*log10(Ph)+7*log10(2*(4/9)*q**5/3)+7*log10(9)
fac=lambda h,d:(1-h)**(-31/26)*(1-(1/h-1)*d*d)**(-15/26)
def D(S,d,tilt=5/6):
    U,V,F,W,Z=S; T=np.linspace(-14,7,2101); t=np.exp(T)/U**2; js=np.arange(-60,60)+.5; c=.5-tilt*js+W*d/F*js
    s=(th((t*F*F)[:,None]*np.ones(len(js)),np.broadcast_to(c,(len(t),len(js))))*np.exp(-np.minimum((t*W*W)[:,None]*js**2,700))).sum(1); return PRE*(T[1]-T[0])*(t**5.5*th(t*U*U,o0(t))*th(t*V*V,o0(t))*th(t*Z*Z,o0(t))*s).sum()
o0=lambda t:np.full_like(t,.5)
if __name__=='__main__':
    print('sum a %.12f, sum 1/p %.12f'%(a.sum(),(1/p).sum()))
    for nm,tl in (('20/3',5/6),('44/3',11/6)):
        H=holder(tl); print("p3'=%s: Hoelder Phi <= %.5g, floor at zero shears 1e%.3f"%(nm,H,low(H)))
        for d in (.0169,.017,.03,.1):
            r=minimize_scalar(lambda h:np.log(fac(h,d)),bounds=(d*d*1.01/(1+d*d),.9),method='bounded',options=dict(xatol=1e-12)); f=np.exp(r.fun); print('   |d_w|<=%.4f: h=%.5f factor %.5f Phi<=%.4g floor 1e%.3f (with (1+d^2)^-7)'%(d,r.x,f,H*f,low(H*f)-7*log10(1+d*d)))
    rng=np.random.default_rng(5); w=0; n=0; mx=0
    for _ in range(400):
        S=150*np.exp(rng.normal(0,.8,5)); d=rng.uniform(-.017,.017) if rng.random()<.5 else rng.uniform(-.2,.2); h=np.exp(rng.uniform(np.log(d*d*1.05/(1+d*d)+1e-12),np.log(.5))); S2=S.copy(); S2[2]*=np.sqrt(1-h); S2[3]*=np.sqrt(1-(1/h-1)*d*d)
        if S2[3]/S2[2]<.02 or S2[3]/S[0]<.05: continue
        n+=1; r=D(S,d)/D(S2,0); mx=max(mx,r); w+=r>1+1e-9
    print('D(d_w)/D(F\',W\';0) on %d random points: largest %.6f, above 1: %d'%(n,mx,w))
    S=np.array([185.3,122.6,1243.5,93.2,196.5]); print('Phi at the published ratios %.4g'%(D(S,0)*np.exp((a*np.log(S)).sum())))
