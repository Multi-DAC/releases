"""Remark (ii) of Section 2: stationary points of (1) without wall flux, n1 = n2 = N and g continuous, at fixed ln U (the scale) and fixed V/D.
Here every derivative of D is the derivative of the winding sum (9), term by term; no difference quotient is used (the lowest eigenvalue is a small remainder of large cancelling terms).
Arguments: number of points of the t grid, limits of ln(t U^2). Controls: homogeneity of D, degree -11, for gradient and Hessian; the gradient against vref.Dcas by differences."""
import sys, warnings, numpy as np; warnings.filterwarnings('ignore')
import vref
from vref import q,PREF,ONE,args,Ealg,v,n1 as s1,n2 as s2,g_ as sg
import sympy as sp
from math import gamma,pi
from scipy.optimize import minimize
n,lo,hi=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); LT=np.linspace(lo,hi,n); DT=LT[1]-LT[0]; J=np.arange(-700,700)+.5; JS=np.arange(60)+.5; JF=np.arange(-160,161)
def half(a):                                    # theta_1/2(a) and its first two derivatives in ln(length), a = t L^2 : d a/d ln L = 2a
    e=np.exp(-a[:,None]*J**2); j2=J**2; f=e.sum(1); f1=-(e*j2).sum(1); f2=(e*j2*j2).sum(1); return f,2*a*f1,4*a*f1+4*a*a*f2
def D2(z):                                      # D, gradient, Hessian in (ln U, ln V, ln F, ln W, ln Z, dw)
    U,V,F,W,Z=np.exp(z[2:7]); dw=z[9]; t=np.exp(LT)/U**2; u,v_,zz=[half(t*L*L) for L in (U,V,Z)]
    j=JF[None,:]; js=JS[:,None]; c=.5-5/6*js; c=c-np.round(c); r=W*dw/F*js; f=j+c+r        # images j_s and -j_s are equal: factor 2
    A=F*F*f*f+W*W*js*js; AF=2*F*F*f*(j+c); AW=2*F*F*f*r+2*W*W*js*js; Ad=2*F*W*f*js         # A = (F(j+c)+W dw js)^2 + W^2 js^2 and first derivatives in ln F, ln W, dw
    AFF=2*F*F*(j+c)*(2*(j+c)+r); AWW=2*F*F*(2*r*r+(j+c)*r)+4*W*W*js*js; AFW=2*F*F*(j+c)*r; AFd=2*F*W*js*(j+c); AWd=2*F*W*js*(j+c+2*r); Add=2*W*W*js*js
    s=np.zeros((10,n))
    for i,tt in enumerate(t):
        e=2*np.exp(-tt*A); s[0,i]=e.sum()
        for k,x in enumerate((AF,AW,Ad)): s[1+k,i]=-tt*(e*x).sum()
        for k,(x,y,xy) in enumerate(((AF,AF,AFF),(AW,AW,AWW),(Ad,Ad,Add),(AF,AW,AFW),(AF,Ad,AFd),(AW,Ad,AWd))): s[4+k,i]=(e*(tt*tt*x*y-tt*xy)).sum()
    w=PREF/gamma(5.5)*DT*t**5.5; I=lambda a,b,c_,d: float(np.sum(w*a*b*c_*d)); D=I(u[0],v_[0],zz[0],s[0]); g=np.zeros(6); H=np.zeros((6,6)); o=(u,v_,zz); ix=(0,1,4)
    for a in range(3):
        k=[o[b][0] for b in range(3)]; k[a]=o[a][1]; g[ix[a]]=I(*k,s[0]); k[a]=o[a][2]; H[ix[a],ix[a]]=I(*k,s[0])
        for b in range(a): k=[x[0] for x in o]; k[a]=o[a][1]; k[b]=o[b][1]; H[ix[a],ix[b]]=H[ix[b],ix[a]]=I(*k,s[0])
        k=[x[0] for x in o]; k[a]=o[a][1]
        for m,p in enumerate((2,3,5)): H[ix[a],p]=H[p,ix[a]]=I(*k,s[1+m])
    k=[x[0] for x in o]
    for m,p in enumerate((2,3,5)): g[p]=I(*k,s[1+m]); H[p,p]=I(*k,s[4+m])
    for m,(a,b) in enumerate(((2,3),(2,5),(3,5))): H[a,b]=H[b,a]=I(*k,s[7+m])
    return D,g,H
vref.Dder=D2                                    # vref.full now uses the exact derivatives
dE=sp.lambdify(args,[sp.diff(Ealg,x) for x in (sg,s1,s2)],cse=True); dG=sp.lambdify(args,[[sp.diff(Ealg,x,y) for y in v] for x in (sg,s1,s2)],cse=True)
def solve(z,N,g,eta,it=40):
    lU=z[2]
    for i in range(it):
        E,D,G,H=vref.full(z,N,N,g,0.); e=np.array(dE(z,N,N,g,0.),float)/D; Gp=np.array(dG(z,N,N,g,0.),float)/D-np.outer(e,ONE)
        A=np.zeros((12,12)); A[:10,:10]=H; A[:10,10]=(Gp[1]+Gp[2])*N; A[:10,11]=Gp[0]*g; A[10,:10]=G+E*ONE; A[10,10]=(e[1]+e[2])*N; A[10,11]=e[0]*g; A[11,2]=1
        s=-np.linalg.solve(A,np.r_[G,E-eta,z[2]-lU]); m=np.abs(np.r_[s[:7],s[10:]]).max(); f=min(1,.1/m); z=z+f*s[:10]; N*=np.exp(f*s[10]); g*=np.exp(f*s[11])
        if m<1e-11: break
    return z,N,g,E,D,G,H
a=np.array([2,2,2,2,3.]); scale=100.
f=lambda r:-(np.log(vref.Dcas(np.r_[np.exp(np.r_[0,r]+np.log(scale)),0.])[0])+a[1:]@r)
b=min((minimize(f,x0,method='Nelder-Mead',options=dict(maxiter=700,xatol=1e-8,fatol=1e-12)) for x0 in ([-.3,1.5,-.4,.1],[0,2,-.7,.4])),key=lambda r:r.fun)
S=np.exp(np.r_[0,b.x]+np.log(scale)); U,V,F,W,Z=S; D=vref.Dcas(np.r_[S,0.])[0]; XY=F*F*U*V*Z/(2*q); N=2*np.sqrt(.5*D)*W*Z*np.sqrt(U*V*XY)/q; X=np.sqrt(XY*U/V); g=2*np.sqrt(2e-3*D)*XY*F*Z/q
z=np.r_[np.log([X,XY/X,U,V,F,W,Z]),0,0,-1e-3]
D0,gD,HD=D2(z); o5=np.ones(5); print('grid %d on [%g,%g]. Homogeneity: -grad.1/D = %.10f (exact 11), 1.H.1/D = %.10f (exact 121)'%(n,lo,hi,-gD[:5].sum()/D0,o5@HD[:5,:5]@o5/D0))
x0=np.r_[z[2:7],z[9]]; h=1e-3; fd=lambda y:vref.Dcas(np.r_[np.exp(y[:5]),y[5]])[0]; num=np.array([(8*(fd(x0+h*k)-fd(x0-h*k))-(fd(x0+2*h*k)-fd(x0-2*h*k)))/(12*h) for k in np.eye(6)]); print('gradient against differences of vref.Dcas: largest gap / D %.1e'%(np.abs(num-gD).max()/D0))
for eta in (0.,7.29e-5):
    z,N,g,E,D,G,H=solve(z,N,g,eta); ev,Q=np.linalg.eigh(H); x=4*np.exp(z[4]-z[0]-z[1]); l=8*q/np.exp(z[2]+z[3]+z[4]+z[6]); xx=x-l; M=xx**2+l*l*z[9]**2
    B=((q*N/np.exp(z[0]+z[3]+z[5]+z[6])-l*z[9]*z[7])**2+(q*N/np.exp(z[1]+z[2]+z[5]+z[6])+l*z[9]*z[8])**2+l*l*(z[7]**2+z[8]**2))/4
    dd=H[9,9]*D; SS=l*l*z[9]**2/4; print('    bound used in the proof: second derivative of E in d_w %.4f D <= H = %.4f D'%(dd/D,(l*l/2+2*B+2*SS+E*D)/D))
    c1,c2=24*B+24*M-816*E*D,2*x*x+2*M-64*E*D; s=-c1/(2*c2); d=np.r_[5+s,5+s,2,2,2,2,2,-(3+s)*z[7],-(3+s)*z[8],0]
    print('E/D %.3e, largest gradient component / D %.0e, a^2/D %.0f, n1 = n2 = %.4f, d_w %.3e: Hessian/D has lowest eigenvalue %.4e, next %.4f; along the curve with d_w fixed, best s %.4f: %.4f (formula (4): %.4f)'%(E,np.abs(G).max(),x*x/D,N,z[9],ev[0],ev[1],s,d@H@d,(18*M-2016*E*D+c1*s+c2*s*s)/D))
