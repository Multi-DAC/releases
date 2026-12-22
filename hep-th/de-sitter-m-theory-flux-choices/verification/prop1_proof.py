"""Proposition 1: the steps of the proof after the curve. Exact algebra (sympy), then each inequality on 4e6 random (beta, sigma, e)."""
import sympy as sp, numpy as np
ok=lambda n,x: print(('ok   ' if x else 'FAIL ')+n)
W,dx,dy,dw,l,c1n,c2n,c3n,P1,P2,P3,E,S,B=sp.symbols('W dx dy dw l c1 c2 c3 P1 P2 P3 E S B')
# W derivative: P1=c1/W - l dw dx, P2=c2/W + l dw dy, l and P3 free of W
f=((c1n/W-l*dw*dx)**2+(c2n/W+l*dw*dy)**2)/4; p1=c1n/W-l*dw*dx; p2=c2n/W+l*dw*dy; Bw=l*(dy*p2-dx*p1)/2
ok('dF/dlnW = -(P1^2+P2^2)/2 + d_w B_w',sp.simplify(W*sp.diff(f,W)+(p1**2+p2**2)/2-dw*Bw)==0)
ok('dF/dd_w = S_w + B_w',sp.simplify(sp.diff(f+l**2*(dx**2+dy**2+dw**2)/4,dw)-l**2*dw/2-Bw)==0)
ok('d2F/dd_w^2 = l^2(1+dx^2+dy^2)/2',sp.simplify(sp.diff(f+l**2*(dx**2+dy**2+dw**2)/4,dw,2)-l**2*(1+dx**2+dy**2)/2)==0)
ff=((c1n-l*dw*dx)**2+(c2n+l*dw*dy)**2+(c3n-l*dx*dy)**2+l**2*(dx**2+dy**2+dw**2))/4; r=lambda y:y.subs({c1n:P1+l*dw*dx,c2n:P2-l*dw*dy,c3n:P3+l*dx*dy})
s=sp.solve([r(sp.diff(ff,dx)),r(sp.diff(ff,dy))],[dx,dy],dict=True)[0]
ok('B_w = -l d_w [l(P1^2+P2^2)-2P1P2P3]/2(l^2-P3^2)',sp.simplify((l*(dy*P2-dx*P1)/2).subs(s)+l*dw*(l*(P1**2+P2**2)-2*P1*P2*P3)/(2*(l**2-P3**2)))==0)
b,g,e,th=sp.symbols('beta sigma e theta'); mu=1+g-26*e; A=2*b+mu; u=4*b+g+2*e; N=(A+1)**2+u; P=A**2+1+g-32*e; h=((A+1)**2+u)/2
ok('c0: 18(1+sg)-2016e-9 sg(A+1)^2/h = 18[1-112e+sg u/N]',sp.simplify(18*(1+g)-2016*e-9*g*(A+1)**2/h-18*(1-112*e+g*u/N))==0)
ok('c1: 24b+24(1+sg)-816e-24 sg th = 12[A+1-42e+sg(1-2th)]',sp.expand(24*b+24*(1+g)-816*e-24*g*th-12*(A+1-42*e+g*(1-2*th)))==0)
ok('N = A^2+4A-mu+28e',sp.expand(N-(A**2+4*A-mu+28*e))==0); ok('N-P = 4A-2-2sg+86e',sp.expand(N-P-(4*A-2-2*g+86*e))==0); ok('4b = 2(A-mu)',sp.expand(4*b-2*(A-mu))==0)
low=2*A+g*(3+g-26*e)+e*(112*A**2-84*A+60-1820*e)-4*g*th*(A+1-42*e)
ok('square - P(1-112e) - sg u - sg^2(1-2th)^2 + 112 e... = lower bound', sp.expand((A+1-42*e+g*(1-2*th))**2-(A**2+1-32*e)*(1-112*e)-g*(1-112*e)-g*u-g**2*(1-2*th)**2-low)==0)
# inequalities, random
R=np.random.default_rng(1); n=4_000_000; g_=10**R.uniform(-6,6,n)*(R.random(n)>.05); b_=10**R.uniform(-6,6,n)*(R.random(n)>.05); w=R.random(n); w=np.where(R.random(n)<.2,10**(-8*w),w); e_=w*(1+g_)/28
mu_=1+g_-26*e_; A_=2*b_+mu_; u_=4*b_+g_+2*e_; N_=(A_+1)**2+u_; P_=A_**2+1+g_-32*e_; p=np.sqrt(np.maximum(1+g_-28*e_,0))/(A_+1); t_=2*b_/(N_*(1-p)); c0=1-112*e_+g_*u_/N_; c1=A_+1-42*e_+g_*(1-2*t_)
print('largest |P3|/l %.6f (<=1/2)'%p.max()); q=c0>=0; print('%d of %d points have c0>=0'%(q.sum(),n)); g_,b_,e_,mu_,A_,u_,N_,P_,t_,c0,c1=[y[q] for y in (g_,b_,e_,mu_,A_,u_,N_,P_,t_,c0,c1)]
eps=1e-12
for nm,x in (('112e <= 1+sg',(1+g_-112*e_)/(1+g_)),('mu >= 43/56 (1+sg)',mu_/(1+g_)-43/56),('theta <= 4b/N',(4*b_/N_-t_)/(1e-300+t_)),('2 sg theta <= (sg/mu) A/(A+3)',(g_/mu_*A_/(A_+3)-2*g_*t_)/(1e-300+g_)),('c1 > 0',c1),('P <= N',(N_-P_)/N_),
  ('lower bound > 0',(2*A_+g_*(3+g_-26*e_)+e_*(112*A_**2-84*A_+60-1820*e_)-4*g_*t_*(A_+1-42*e_))/(2*A_+g_*(3+g_))),('Delta = c1^2 - P c0 > 0',(c1**2-P_*c0)/(c1**2/(1+A_)))):
    print('%-32s smallest (scaled) %.3e'%(nm,x.min()),'ok' if x.min()>=-eps else 'FAIL')
print('112A^2-121A+60 discriminant',121**2-4*112*60,'; 52/(43/13) = %.2f ; 1820/112*56/43 = %.2f'%(52*13/43,1820/112*56/43))
