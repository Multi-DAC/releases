"""r(m) for the single pair u = (pi,0,0,pi), v = (pi,pi,pi,pi) on 8x1, m = 0.001 ... 1.999, step 0.001, 32 holonomy angles."""
import numpy as np
from z2 import k
u,v=(1,0,0,1),(1,1,1,1); ms=np.arange(1,2000)/1000
R=np.array([(lambda a: a[0]**2/(a[1]*a[2]))(k([u[::-1]+v,u+u,v+v],m,32)) for m in ms])
bad=ms[~(R>1)]; print("r <= 1 (or undefined) at",len(bad),"masses:",bad[:5],"...",bad[-5:])
runs=np.split(bad,np.flatnonzero(np.diff(bad)>.0015)+1) if len(bad) else []; print([(float(a[0]),float(a[-1])) for a in runs])
good=ms<(runs[-1][0] if runs else 2); i=R[good].argmin(); print("smallest r below the last bad run:",R[good][i],"at m =",ms[good][i],"; largest:",np.nanmax(R),"at",ms[np.nanargmax(R)])
for m in (.1,.2,.3,.4,.45,.5,.55,.6,.7,.8,.9,.95,.99,1.,1.01,1.1,1.3,1.5,1.7,1.8,1.9): print(m,round(float(R[round(m*1000)-1]),4),end="; ")
print()
