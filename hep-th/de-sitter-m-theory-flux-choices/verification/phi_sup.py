"""Section 3: the last factor of (8) is at least 9^7 (grid); the largest Phi found numerically for the two tilts, and with W d_w/F = tau."""
import numpy as np, vref; from vref import q,k2; from scipy.optimize import minimize
a,b=np.meshgrid(np.linspace(1e-6,1/3,2001),np.linspace(1e-6,.5,3001)); ok=(a<=b+1e-15)&(b<=(1-a)/2+1e-15); h=np.where(ok,(a*b)**7*(2*(1-b)/(1+a))**15,0); i=np.unravel_index(h.argmax(),h.shape); print('largest (w n2)^7 rho^15 * 9^7 = %.9f at w=%.5f n2=%.5f'%(h.max()*9**7,a[i],b[i]))
ex=np.array([44,16,31,15,37])/13; J=vref.JS
def D(S,tilt):
    U,V,F,W,Z=S; t=np.exp(vref.LT)/U**2; c=.5-tilt*J; s=2*np.sum(vref.th((t*F*F)[:,None],c[None,:])*np.exp(-np.minimum((t*W*W)[:,None]*J**2,700)),axis=1)
    return vref.PREF/vref.gamma(5.5)*vref.DT*np.sum(t**5.5*vref.th(t*U*U,.5)*vref.th(t*V*V,.5)*vref.th(t*Z*Z,.5)*s)
for tl,nm in ((5/6,'20/3'),(11/6,'44/3')):
    best=-1
    for x0 in ([-.3,1.9,-.6,.1],[0,.5,0,0],[-.3,0,.5,0],[0,1.,1.,.2],[-.4,-.7,-.2,0],[-.4,-1.2,.6,.3]):
        r=minimize(lambda x:-(np.log(D(150*np.exp(np.r_[0,x]),tl))+ex@(np.r_[0,x]+np.log(150))),x0,method='Nelder-Mead',options=dict(maxiter=900,xatol=1e-7,fatol=1e-11))
        if -r.fun>best: best=-r.fun; bx=r.x
    P=np.exp(best); print("p3'=%s: sup Phi %.4e at log ratios"%(nm,P),np.round(bx,3),' |Cas| floor 1e%.2f'%(np.log10(32*q*k2*(6*(2/3)**2*q**5)**7)-13*np.log10(P)))
for tau in (0.,.0027,-.0027,.01,-.01):
    best=-1
    for x0 in ([-.3,1.9,-.6,.1],[-.4,-.7,-.2,0]):
        def f(x): S=150*np.exp(np.r_[0,x]); return -(np.log(vref.Dcas(np.r_[S,tau*S[2]/S[3]])[0])+ex@np.log(S))
        r=minimize(f,x0,method='Nelder-Mead',options=dict(maxiter=500,xatol=1e-6,fatol=1e-10)); best=max(best,-r.fun)
    print('tau %+.4f: sup Phi %.4e, floor 1e%.2f'%(tau,np.exp(best),np.log10(32*q*k2*(6*(2/3)**2*q**5)**7)-13*best/np.log(10)),flush=True)
