"""Section 3, windings around the long circle y. 1) the two constants of the bound; 2) the straight-line sum itself against the bound, on 257 shapes; 3) the bound on the list, and the true fraction at the published solution.
Control: an earlier form of the bound that ignored the displacement along V is evaluated beside it; the sum exceeds it."""
import numpy as np, json, sys
from scipy.integrate import quad
from scipy.optimize import minimize
pi=np.pi; q=(2*pi)**3; kap2=(2*pi)**8/2; pre=256*kap2/(2*pi**5.5)
def th(c,y):
    """sum_j exp(-y (j+c)^2), direct or by Poisson"""
    if y>1: j=np.arange(-12,13); return np.exp(-y*(j+c)**2).sum()
    k=np.arange(1,13); return np.sqrt(pi/y)*(1+2*(np.exp(-pi*pi*k*k/y)*np.cos(2*pi*k*c)).sum())
def th0m1(y):
    if y>1: j=np.arange(1,13); return 2*np.exp(-y*j*j).sum()
    return th(0,y)-1
def I(f): return quad(lambda s: f(np.exp(s)),-40,0,limit=400)[0]+quad(lambda s: f(np.exp(s)),0,8,limit=400)[0]
norm=lambda g,p: I(lambda v: abs(g(v))**p)**(1/p)
h=lambda v: v*th(.5,v)
def const(n2=2/3,dw=.017,nhat=.5): return 4*(1+dw**2)*nhat/(q*n2)**2*pre*np.sqrt(pi)
c=const()
sup=max(v*th0m1(v) for v in np.exp(np.linspace(-6,4,4001)))
N1=norm(h,4)**3*norm(lambda v: v*v*th0m1(v),4)
N2=sup*norm(h,4)**3*norm(lambda v: v*th0m1(v),4)
print("sup y(theta_0-1) =",round(sup,6)); A,B=c*N1,c*N2
print(f"plain: {A:.2f}/(F Y^2) + {B:.2f}/(F V^2)")
old=c*norm(h,4)**4*sup; print(f"control, the bound without the displacement along V: {old:.1f}/(F V^2)")
# 2) the straight-line sum: images n around y, j_u,j_v,j_z,j_s half-integers, F averaged over x
def Dw(L,tb):
    X,Y,U,V,F,W,Z=L
    f=lambda t: t**5.5*th(.5,t*U*U)*th(.5,t*Z*Z)*th(.5,t*W*W)*np.sqrt(pi/(t*F*F))*sum(2*np.exp(-t*(n*Y)**2)*th((.5-tb*n)%1,t*V*V) for n in range(1,60))
    m=np.log(1/max(Y,1e-9)**2); return pre*quad(lambda s: f(np.exp(s)),m-14,m+7,limit=600)[0]
def D0(L):
    X,Y,U,V,F,W,Z=L
    def f(t):
        s=0
        for js in np.arange(-11.5,12): s+=np.exp(-t*(W*js)**2)*th((.5-5/6*js)%1,t*F*F)
        return t**5.5*th(.5,t*U*U)*th(.5,t*V*V)*th(.5,t*Z*Z)*s
    m=np.log(1/min(U,V,W,Z)**2); return pre*quad(lambda s: f(np.exp(s)),m-16,m+7,limit=600)[0]
rng=np.random.default_rng(3); worst=0; worst_old=0
def ratio(L,dy):
    X,Y,U,V,F,W,Z=L; tb=.5-(Y/V)*dy
    # the bound without D in it: D_wind (Y U W Z)^2 against pre sqrt(pi) (N1/(F Y^2)+N2/(F V^2))
    lhs=Dw(L,tb)*(Y*U*W*Z)**2; k=pre*np.sqrt(pi)
    return lhs/(k*(N1/(F*Y*Y)+N2/(F*V*V))), lhs/(k*norm4/(F*V*V))
norm4=norm(h,4)**4*sup
for VY in (.05,.2,1,5,20,100,300):
    L=[100]*7; L[3]=100*VY; r=ratio(L,0); print(f"  V/Y={VY:<6} sum/new bound {r[0]:.4f}   sum/control {r[1]:.4g}")
for i in range(250):
    L=100*np.exp(rng.normal(0,1.8,7)); r=ratio(L,rng.normal(0,.5) if i%2 else 0); worst=max(worst,r[0]); worst_old=max(worst_old,r[1])
print(f"250 random shapes, half with d_y: largest sum/new bound {worst:.4f}; sum/control {worst_old:.4g}")
R=json.load(open('crossings_1_1_1.json')); b=[1276.22/(o['L'][4]*o['L'][1]**2)+862.65/(o['L'][4]*o['L'][3]**2) for o in R]; print(f"on the {len(R)} crossings of the list the bound lies between {min(b):.3e} and {max(b):.3e}")
P=[1.68236e6,8276.37,185.307,122.617,1243.52,93.2368,196.492]; tb=.5-P[1]/P[3]*9.95e-6; print(f"published solution: bound {1276.22/(P[4]*P[1]**2)+862.65/(P[4]*P[3]**2):.3e}, true fraction {Dw(P,tb)/D0(P):.3e}")
