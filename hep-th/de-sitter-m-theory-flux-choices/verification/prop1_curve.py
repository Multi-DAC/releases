"""Proposition 1: the curve X,Y -> lam^(5+s), U..Z -> lam^2, d_w fixed, d_x,d_y -> lam^(-3-s) scales every bracket of (1) as one power; equations (3) and (4), exactly (sympy)."""
import sympy as sp
X,Y,U,V,F,W,Z,dx,dy,dw,q,n1,n2,g,lam=sp.symbols('X Y U V F W Z dx dy dw q n1 n2 g lam',positive=True); s,t=sp.symbols('s t',real=True)
def terms(X,Y,U,V,F,W,Z,dx,dy,dw):
    l=8*q/(U*V*F*Z); return [4*F/(X*Y),l,l*dx,l*dy,l*dw,q*n1/(X*V*W*Z)-l*dw*dx,q*n2/(Y*U*W*Z)+l*dw*dy,q*g/(X*Y*F*Z)-l*dx*dy]
T0=terms(X,Y,U,V,F,W,Z,dx,dy,dw); m=lam**(5+s); T1=terms(m*X,m*Y,lam**2*U,lam**2*V,lam**2*F,lam**2*W,lam**2*Z,dx*lam**(-3-s),dy*lam**(-3-s),dw)
for nm,A,B,w in zip(('a','l','l dx','l dy','l dw','P1','P2','P3'),T0,T1,(-8-2*s,-8,-11-s,-11-s,-8,-11-s,-11-s,-14-2*s)): print('%-5s scales as lam^(%s): %s'%(nm,w,sp.simplify(sp.powsimp(sp.expand(B-A*lam**w),force=True))==0))
a,x,S,B,G,D,E,M=sp.symbols('a x S B G D E M',real=True); l=a-x
f=((a*sp.exp((-8-2*s)*t)-l*sp.exp(-8*t))**2/4+S*sp.exp(-16*t)+B*sp.exp((-22-2*s)*t)+G*sp.exp((-28-4*s)*t)-D*sp.exp(-22*t))*sp.exp((-20-2*s)*t)
d1=sp.expand(sp.diff(f,t).subs(t,0)); e0,e1=[sp.Poly(d1,s).coeff_monomial(m) for m in (1,s)]; sol=sp.solve([e0,e1,x**2/4+S+B+G-D-E],[G,D,a],dict=True)[0]
sub=lambda y: sp.simplify(sp.expand(y).subs(S,(M-x**2)/4))            # M = x^2 + 4S
print('G =',sub(sol[G]),'; D =',sub(sol[D]),'; x a =',sub(sol[a]*x))
d2=sp.Poly(sp.expand(sp.diff(f,t,2).subs(t,0)),s); c=[sp.simplify(sub(d2.coeff_monomial(m).subs({G:sol[G],D:sol[D]}))) for m in (1,s,s**2)]; aa=sub(sol[a])
print('c0 - (18M-2016E) =',sp.simplify(c[0]-(18*M-2016*E)),'; c1 - (24B+24M-816E) =',sp.simplify(c[1].subs(a,aa)-(24*B+24*M-816*E)),'; c2 - (2a^2+2M-64E) =',sp.simplify((c[2]-(2*a**2+2*M-64*E)).subs(a,aa)))
