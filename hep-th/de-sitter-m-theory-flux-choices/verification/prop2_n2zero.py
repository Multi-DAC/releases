"""Proposition 2 with shears: n2 = 0 is impossible at a stationary point with E = 0 and k >= 1. A1: the stationarity conditions, derived from (1). A2: random points obeying them; with n2 = 0 none is feasible, with n2 free (control) many are."""
import numpy as np, sympy as sp
rng=np.random.default_rng(1221)
X,Y,U,V,F,W,Z,k = sp.symbols('X Y U V F W Z k', positive=True); dx,dy,dw,n1,n2,g,q = sp.symbols('d_x d_y d_w n1 n2 g q', real=True)
a=4*F/(X*Y); l=8*q/(U*V*F*Z); x=a-l
P1=q*n1/(X*V*W*Z)-l*dw*dx; P2=q*n2/(Y*U*W*Z)+l*dw*dy; P3=q*g/(X*Y*F*Z)-l*dx*dy; wall=2*q*k**2/(3*Z*(X*U)**2)
pos=x**2/4+l**2*(dx**2+dy**2+dw**2)/4+P1**2/4+P2**2/4+P3**2/4+wall
print('A1 d/d d_y :', sp.simplify(sp.diff(pos,dy)-l/2*(l*dy+dw*P2-dx*P3)))
r=sp.symbols('r',positive=True); N1=(P1**2+l**2*dx**2)/4; N2=(P2**2+l**2*dy**2)/4; G=P3**2/4
dX=sp.diff(pos.subs({X:r*X,dx:dx/r},simultaneous=True),r).subs(r,1); dY=sp.diff(pos.subs({Y:r*Y,dy:dy/r},simultaneous=True),r).subs(r,1)
print('A1 d/dlnX, d/dlnY :', sp.simplify(dX-(-x*a/2-2*N1-2*G-2*wall)), sp.simplify(dY-(-x*a/2-2*N2-2*G)))
print('A1 n2=0: (1+dw^2) 4N2 = (1+dw^2)^2 l^2 dy^2 :', sp.simplify(((1+dw**2)*4*N2-(1+dw**2)**2*l**2*dy**2).subs(n2,0)))
# --- A2: sample all points obeying E=0, the two log-derivatives, the curve, and d_y-stationarity (l=1 sets the scale). c = the n2 bracket.
def sample(N, zero):
    x=-rng.uniform(0,1,N); a=1+x; dw=rng.normal(0,.5,N)*rng.choice([.01,.1,1],N); w=10**rng.uniform(-9,-.5,N)
    G=w+x*x/4+dw*dw/4; n2h=-x*a/4-G; ok=n2h>0; x,a,dw,w,G,n2h=[v[ok] for v in (x,a,dw,w,G,n2h)]
    P3=2*np.sqrt(G)
    if zero: dy=np.sqrt(4*n2h/(1+dw*dw)); P2=dw*dy
    else:
        t=rng.uniform(0,2*np.pi,len(x)); dy=2*np.sqrt(n2h)*np.sin(t); P2=2*np.sqrt(n2h)*np.cos(t)
    ddx=(dy+dw*P2)/P3; n1h=n2h-w            # n1h is forced; it must be at least dx^2/4
    return len(x), int((n1h>=ddx**2/4).sum()), (P3).max(), (n2h*(1+dw**2)/(ddx**2/4)).max() if zero else np.nan
print('A2 n2=0 : tried %d, feasible %d, max |P3|/l %.4f (claim <=1/2), max (1+dw^2)n2/(l^2 dx^2/4D) %.4f (claim <=1/4)'%sample(4000000,True))
print('A2 control, n2 free: tried %d, feasible %d'%sample(4000000,False)[:2])
