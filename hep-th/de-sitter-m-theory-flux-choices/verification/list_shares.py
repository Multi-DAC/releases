"""The identities for the shares with shears (Section 3), and the ranges of |d_w| and |W d_w/F|, on the crossings of crossings_1_1_1.json."""
import json, numpy as np, vref; from vref import q,k2; from scipy.optimize import minimize
R=json.load(open('crossings_1_1_1.json')); w_=[]
for o in R:
    X,Y,U,V,F,W,Z=o['L']; dx,dy,dw=o['d']; D=vref.Dcas(np.r_[U,V,F,W,Z,dw])[0]; a=4*F/(X*Y); l=8*q/(U*V*F*Z); x=a-l; P1=q*o['n1']/(X*V*W*Z)-l*dw*dx; P2=q*o['n2']/(Y*U*W*Z)+l*dw*dy; P3=q*o['g0']/(X*Y*F*Z)-l*dx*dy
    w=2*q/(3*Z*(X*U)**2)/D; N1=(P1**2+l*l*dx*dx)/4/D; N2=(P2**2+l*l*dy*dy)/4/D; G=P3**2/4/D; S=l*l*dw*dw/4/D; xh=x*x/4/D; m2=(q*o['n2']/(Y*U*W*Z))**2/4/D
    w_.append((abs(N2-N1-w),abs(G-w-xh-S),abs(N2-.5*(1-w-2*xh-2*S)),abs(l/a-2*(1-N2-S)/(1+w)),m2/N2/(1+dw*dw)-1,abs(W*dw/F),abs(dw),l*l*dw*dw*a/(2*abs(x)**3)))
m=np.array(w_).max(0); print('201 crossings, largest: |n2-n1-w| %.1e |g-w-x-S| %.1e |n2-(1-w-2x-2S)/2| %.1e |rho-2(1-n2-S)/(1+w)| %.1e ; m2/(n2(1+dw^2))-1 %.1e ; |W dw/F| %.2e |dw| %.2e'%tuple(m[:7]))
