"""Section 3: the solution of [1] at V = 0, followed while the number of wall-flux units k is lowered from 1 as a continuous parameter."""
import numpy as np, crossings as s2
from vref import q,Z0,units
s2.lean(); r=s2.newton(Z0,[79855.6432,2/3,2/3,1.])
def shares(z,p,D):
    X,Y,U,V,F,W,Z=np.exp(z[:7]); dx,dy,dw=z[7:]; a=4*F/(X*Y); l=8*q/(U*V*F*Z)
    return dict(lock=.25*(a-l)**2/D,shear=.25*l*l*(dx*dx+dy*dy+dw*dw)/D,n1=.25*(q*p[1]/(X*V*W*Z)-l*dw*dx)**2/D,n2=.25*(q*p[2]/(Y*U*W*Z)+l*dw*dy)**2/D,g=.25*(q*p[0]/(X*Y*F*Z)-l*dx*dy)**2/D,w=2*q*p[3]**2/(3*Z*(X*U)**2)/D,a2=a*a/D)
z,p,D,ev,T,sl,m=r; print('k   g_crossing  |Cas|/M4^4  residual  two lowest eigenvalues/D   shares')
ks=np.r_[np.linspace(1,.1,19)[1:],.05]; k0=1.
for k in ks:
    h=k-p[3]; z2=z+T['k'][0]*h; p2=list(p); p2[0]*=np.exp(T['k'][1]*h); p2[3]=k; z,p,D,ev,T,sl,m=s2.newton(z2,p2,it=14); sh=shares(z,p,D)
    if k in (.9,.5,.1) or k<=.3 and abs(k*10-round(k*10))<1e-9 or k<.1: print('%.2f %11.2f 1e%.3f %.0e  %.4e %.3e  '%(k,p[0],np.log10(units(z,D)),m,ev[0],ev[1]),{a:round(float(b),6) for a,b in sh.items()})
