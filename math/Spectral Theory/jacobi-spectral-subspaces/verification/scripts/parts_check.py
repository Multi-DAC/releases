# Independent spot checks of formulas in Sections 7-9 of main.tex. Each prints value vs formula; a wrong factor shows.
import mpmath as mp
mp.mp.dps=20
k=mp.mpc(.9,.07)
I1=mp.quad(lambda s:1/(2*mp.cosh(s)-2*mp.cos(k)),[-40,-5,0,5,40]); I2=mp.quad(lambda s:1/(-2*mp.cosh(s)-2*mp.cos(k)),[-40,-5,0,5,40])
print('free integrals',mp.nstr(I1-(mp.pi-k)/mp.sin(k),3),mp.nstr(I2+k/mp.sin(k),3),'sign of Im z',mp.sign(mp.im(2*mp.cos(k))))
p=mp.mpf('1.3')
f=lambda th,p: mp.exp(th*p)*mp.quad(lambda s:mp.exp(-1j*p*s)/(2*mp.cosh(s+1j*th)-2),[-60,-10,-2,0,2,10,60])
print('Lambda_free at theta=pi, pi/2 vs formula',mp.nstr(f(mp.pi,p),10),mp.nstr(f(mp.pi/2,p),10),mp.nstr(-2*mp.pi*p/(1-mp.exp(-2*mp.pi*p)),10))
h=lambda p: mp.exp(mp.pi/2*(p+.5j))*mp.quad(lambda s:mp.exp(-1j*(p+.5j)*s)/(2j*mp.sinh(s)-2),[-80,-10,-2,0,2,10,80])
print('|Lambda_+| free',mp.nstr(abs(h(p)),10),mp.nstr(2*mp.pi*abs(p+.5j)/(1+mp.exp(-2*mp.pi*p)),10))
P=lambda x: mp.sech(mp.pi*x)
print('int P, x^2P',mp.nstr(mp.quad(P,[-20,0,20]),8),mp.nstr(mp.quad(lambda x:x*x*P(x),[-20,0,20]),8))
X=mp.mpf(7); g=lambda z: 4*(z/X)/(1+z/X)**2; V=lambda z: 8/(1+z/X); y=p/X
print('kappa, m',mp.nstr(mp.re(g(1j*p))-8*y*y/(1+y*y)**2,3),mp.nstr(-mp.im(V(1j*p))-8*y/(1+y*y),3))
phi=lambda u:u*(1-u)/(1+u)**3
print('x d/dx',mp.nstr(mp.diff(lambda u:u/(1+u)**2,1.7)*1.7-phi(mp.mpf(1.7)),3),'turning',[mp.nstr(mp.findroot(mp.diffun(phi),x0),8) for x0 in(.25,3.7)],2-mp.sqrt(3),2+mp.sqrt(3))
# equation (ray) itself: solve a finite chain eigenvector, plug in
import numpy as np
N=400; n=np.arange(1,N+1); ep,XX=.6,9.
a=lambda x:1-4*ep/(1+x/XX)*.2; hh=1.6*ep   # hill 8*ep*.2: V=hh/(1+x/X)
T=np.diag(a(n[:-1]+.5),1)+np.diag(a(n[:-1]+.5),-1)-1j*np.diag(4*ep*(n/XX)/(1+n/XX)**2)
w,v=np.linalg.eig(T); i=np.argmin(w.imag); z=w[i]; psi=v[:,i]/v[0,i]/a(.5)
F=lambda W: complex(np.sum(psi*np.power(complex(W),n)))
zt=mp.mpc(-.1,.8)
vv=lambda t:hh*XX*mp.exp(-t*XX); gg=lambda t:4*ep*XX*(1-t*XX)*mp.exp(-t*XX)
L=(2*mp.cosh(zt)-z)*F(mp.exp(zt))-mp.quad(lambda t:(vv(t)*mp.cosh(zt-t/2)+1j*gg(t))*F(mp.exp(zt-t)),[0,.1,.5,2,6])
print('eq (ray): left side',mp.nstr(L,12),'should be 1; z=',z)
