"""The reference potential of [1] with b = 0, equation (1) of the note, in the seven log-lengths and three shears. V in units M_4^4 = kappa^2 E / V_7 (equation (2)); D is the winding sum (9) by quadrature in ln t.
full(): E/D, D, and gradient and Hessian of ln-scaled E/V_7, divided by D. Derivatives of D are difference quotients (step 0.01); exact ones are in nowall_exact.py.
Run by itself it reproduces the four energies printed in [1]."""
import numpy as np, sympy as sp
from math import pi,gamma
q=(2*pi)**3; k2=(2*pi)**8/2; PREF=256*k2*gamma(5.5)/(2*pi**5.5)
LT=np.linspace(-9.5,7.0,150); DT=LT[1]-LT[0]; JS=np.arange(70)+.5
def th(a,c):
    c=c-np.round(c); d=0; p=1.
    for j in range(-5,6): d=d+np.exp(-np.minimum(a*(j+c)**2,700))
    for m in range(1,5): p=p+2*np.cos(2*pi*m*c)*np.exp(-np.minimum(pi*pi*m*m/a,700))
    return np.where(a>1.5,d,np.sqrt(pi/a)*p)
def Dcas(P):                                    # P (n,6): U V F W Z dw ; F-displacement F(jt - 5/6 js) + W dw js ; js -> -js, jt -> -jt symmetric, so js>0 counted twice
    P=np.atleast_2d(P); U,V,F,W,Z,dw=[P[:,i,None] for i in range(6)]; t=np.exp(LT)[None,:]/U**2; c=.5-5/6*JS[None,None,:]+(W*dw/F)[:,:,None]*JS[None,None,:]
    s=2*np.sum(th((t*F*F)[:,:,None],c)*np.exp(-np.minimum((t*W*W)[:,:,None]*JS**2,700)),axis=2)
    return PREF/gamma(5.5)*DT*np.sum(t**5.5*th(t*U*U,.5)*th(t*V*V,.5)*th(t*Z*Z,.5)*s,axis=1)
def Dder(z):                                    # value, gradient, Hessian of D in (lnU..lnZ, dw) by 4th/2nd-order differences
    x0=np.r_[z[2:7],z[9]]; h=np.r_[np.full(5,.01),.01]; I=np.diag(h); f=lambda A:Dcas(np.c_[np.exp(A[:,:5]),A[:,5]])
    pts=[x0]+[x0+s*I[i] for i in range(6) for s in (1,-1,2,-2)]+[x0+a*I[i]+b*I[j] for i in range(6) for j in range(i) for a,b in ((1,1),(1,-1),(-1,1),(-1,-1))]
    v=f(np.array(pts)); D=v[0]; g=np.zeros(6); H=np.zeros((6,6)); k=1
    for i in range(6): a,b,c,d=v[k:k+4]; k+=4; g[i]=(8*(a-b)-(c-d))/(12*h[i]); H[i,i]=(16*(a+b)-(c+d)-30*D)/(12*h[i]**2)
    for i in range(6):
        for j in range(i): a,b,c,d=v[k:k+4]; k+=4; H[i,j]=H[j,i]=(a-b-c+d)/(4*h[i]*h[j])
    return D,g,H
L=sp.symbols('X Y U V F W Z'); d=sp.symbols('dx dy dw'); n1,n2,g_,kw=sp.symbols('n1 n2 g kw'); X,Y,U,V,F,W,Z=[sp.exp(l) for l in L]; Q=sp.Float(q,17)
a=4*F/(X*Y); lB=8*Q/(U*V*F*Z); R=sp.Rational
Ealg=R(1,4)*((a-lB)**2+lB**2*(d[0]**2+d[1]**2+d[2]**2)+(Q*n1/(X*V*W*Z)-lB*d[2]*d[0])**2+(Q*n2/(Y*U*W*Z)+lB*d[2]*d[1])**2+(Q*g_/(X*Y*F*Z)-lB*d[0]*d[1])**2)+2*Q*kw**2/(3*Z*(X*U)**2)
v=L+d; args=(v,n1,n2,g_,kw); _E=sp.lambdify(args,Ealg,cse=True); _G=sp.lambdify(args,[sp.diff(Ealg,x) for x in v],cse=True); _H=sp.lambdify(args,sp.hessian(Ealg,v),cse=True); _g=sp.lambdify(args,sp.diff(Ealg,g_),cse=True)
IX=[2,3,4,5,6,9]; ONE=np.r_[np.ones(7),0,0,0]
def full(z,n1,n2,g,kw=1.):                      # returns E, D, gradient and Hessian of ln-scaled V4 = E exp(-sum lnL): G = dE - E*ONE, H likewise, all divided by D
    D,gD,HD=Dder(z); E=_E(z,n1,n2,g,kw)-D; G=np.array(_G(z,n1,n2,g,kw),float); H=np.array(_H(z,n1,n2,g,kw),float); G[IX]-=gD; H[np.ix_(IX,IX)]-=HD
    H=H-np.outer(G,ONE)-np.outer(ONE,G)+E*np.outer(ONE,ONE); G=G-E*ONE; return E/D,D,G/D,H/D
def relax(z,n1,n2,g,kw=1.,it=12,tol=1e-9):
    z=np.array(z,float)
    for i in range(it):
        E,D,G,H=full(z,n1,n2,g,kw); s=-np.linalg.solve(H,G); m=np.max(np.abs(s[:7])); z=z+s*min(1,.15/m)
        if m<tol: break
    E,D,G,H=full(z,n1,n2,g,kw); return z,E,D,G,H,i
units=lambda z,D: D*k2/(np.exp(np.sum(z[:7]))/16)     # |Cas|/M4^4
def cross(z,n1,n2,g,kw=1.):                     # g at which the minimum has V=0
    for i in range(12):
        z,E,D,G,H,_=relax(z,n1,n2,g,kw,it=8,tol=1e-7); dg=-E*D/_g(z,n1,n2,g,kw); g+=np.clip(dg,-.1*g,.1*g)
        if abs(dg)<1e-5*g/1e2: break
    return z,g,E,D,H,dg
Z0=np.r_[np.log([1.68236e6,8276.37,185.307,122.617,1243.52,93.2368,196.492]),8.83e-8,9.95e-6,-6.04e-4]
if __name__=='__main__':
    import time; t=time.time(); D=Dcas(np.r_[np.exp(Z0[2:7]),0.])[0]; print('D at the paper lengths %.6e (paper: D*=2.58348e-17)'%D)
    z=Z0
    for g,want in ((79966,'7.02e-35'),(79974,'7.02e-35+4.55e-36=7.475e-35'),(79854,'-1.15e-36'),(79862,'+4.42e-36')):
        z,E,D,G,H,i=relax(z,2/3,2/3,g); ev=np.linalg.eigvalsh(H); print('g=%d: V/M4^4 = %.4e  (paper %s) steps %d, |G| %.0e, lowest eig/D %.3g'%(g+2,E*units(z,D),want,i,np.abs(G).max(),ev[0])); 
        if g==79966: print('   lengths',' '.join('%.6g'%x for x in np.exp(z[:7])),'shears',z[7:],'|Cas|/M4^4 %.4e'%units(z,D))
    z,g,E,D,H,dg=cross(z,2/3,2/3,79860.); print('V=0 at g_eff = %.4f ; %.1f s'%(g,time.time()-t))
