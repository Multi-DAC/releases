"""Section 4: the solutions with V = 0, followed in n1. Newton in 11 unknowns (seven log-lengths, three shears, g), with a predictor in n1, n2 or k.
Arguments: N2 class k. Class 1 is the class of the published model, n_i = 2 N_i/3 with N_i odd; class 0 has n_i = 4 N_i/3. Allowed g_eff: 2 or 6 mod 8 in class 1, 4 mod 8 in class 0.
Writes crossings_<N2>_<class>_<k>.json, one row per n1: g0, |Cas|/M_4^4, dV/dg, lengths, shears."""
import sys, json, time, numpy as np, sympy as sp, vref
from vref import q,args,Ealg,v,ONE,units,Z0,n1 as s1,n2 as s2,g_ as sg,kw as sk
def residues(N1,N2,cos):                         # allowed |g_eff| mod 8 for |n_i| = 2N_i/3 (coset 1) or 4N_i/3 (coset 0), over all signs
    if cos==0: return [4]
    out=set()
    for s1 in (1,-1):
        for s2 in (1,-1):
            b=[]
            for N in (s1*N1,s2*N2): b.append({bb%4 for bb in range(-23,24,2) if (N-5*bb)%6==0 and ((N-5*bb)//6)%2})
            out|={(-2*x*y)%8 for x in b[0] for y in b[1]}|{(2*x*y)%8 for x in b[0] for y in b[1]}
    return sorted(out)
FULL=(vref.LT,vref.DT,vref.JS)
def lean(): vref.LT=np.linspace(-7.6,6.2,84); vref.DT=vref.LT[1]-vref.LT[0]; vref.JS=np.arange(36)+.5
dE=sp.lambdify(args,[sp.diff(Ealg,x) for x in (sg,s1,s2,sk)],cse=True); dG=sp.lambdify(args,[[sp.diff(Ealg,x,y) for y in v] for x in (sg,s1,s2,sk)],cse=True)
def newton(z,p,it=9,tol=2e-10):                  # p=[g,n1,n2,k]; solve G=0,E=0 for z,g ; returns predictor slopes too
    z=z.copy(); p=list(p)
    for i in range(it):
        E,D,G,H=vref.full(z,p[1],p[2],p[0],p[3]); e=np.array(dE(z,p[1],p[2],p[0],p[3]),float)/D; Gp=np.array(dG(z,p[1],p[2],p[0],p[3]),float)/D-np.outer(e,ONE)
        A=np.zeros((11,11)); A[:10,:10]=H; A[:10,10]=Gp[0]*p[0]; A[10,:10]=G+E*ONE; A[10,10]=e[0]*p[0]; s=-np.linalg.solve(A,np.r_[G,E]); m=np.max(np.abs(np.r_[s[:7],s[10]])); f=min(1,.12/m); z=z+f*s[:10]; p[0]*=np.exp(f*s[10])
        if m<tol: break
    ev=np.linalg.eigvalsh(H); T={}
    for j,nm in ((1,'n1'),(2,'n2'),(3,'k')): t=-np.linalg.solve(A,np.r_[Gp[j],e[j]]); T[nm]=(t[:10],t[10])
    return z,p,D,ev,T,e[0],m
def go(z,p,j,target,T,n):                         # continuation in parameter j to target in n steps (log steps)
    nm={1:'n1',2:'n2',3:'k'}[j]
    for x in np.geomspace(p[j],target,n+1)[1:]:
        h=x-p[j]; z=z+T[nm][0]*h; p[0]*=np.exp(T[nm][1]*h); p[j]=x; z,p,D,ev,T,sl,m=newton(z,p)
    return z,p,D,ev,T,sl,m
if __name__=='__main__':
    t0=time.time(); LIMIT=600; N2,cos,kw=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); r=newton(Z0,[79855.6432,2/3,2/3,1.])
    if N2==1 and cos and kw==1:
        gf=r[1][0]; lean(); r=newton(r[0],r[1]); print('CONTROL lean grid against full grid: V=0 at g_eff %.5f and %.5f'%(r[1][0],gf))
    else: lean(); r=newton(r[0],r[1])
    f=2/3 if cos else 4/3; z,p,D,ev,T,sl,m=r
    if kw!=1: z,p,D,ev,T,sl,m=go(z,p,3,kw,T,10)
    if f*N2!=2/3: z,p,D,ev,T,sl,m=go(z,p,2,f*N2,T,int(8*np.log2(f*N2*1.5))+1)
    rows=[]; res=residues(1 if cos else 2,N2,cos); N1=1 if cos else 0; end=None
    while time.time()-t0<LIMIT:
        x=f*N1; h=x-p[1]; z2=z+T['n1'][0]*h; p2=list(p); p2[0]*=np.exp(T['n1'][1]*h); p2[1]=x
        try: z,p,D,ev,T,sl,m=newton(z2,p2)
        except np.linalg.LinAlgError: end='singular at n1=%.2f'%x; break
        if m>1e-6 or ev[0]<=0 or not np.isfinite(p[0]): end='n1=%.2f: step %.0e lowest eig %.2g g %.1f'%(x,m,ev[0],p[0]); break
        cu=units(z,D); rows.append(dict(n1=x,n2=f*N2,k=kw,g0=p[0],cas=cu,slope=sl*cu,ev=float(ev[0]),L=np.exp(z[:7]).tolist(),d=z[7:].tolist())); N1+=2 if cos else 1
    json.dump(rows,open('crossings_%d_%d_%g.json'%(N2,cos,kw),'w'))
    print('n2=%.3f wall %g coset %d: |g_eff| mod 8 in %s; %d values of n1, stops: %s (%.0f s)'%(f*N2,kw,cos,res,len(rows),end or 'TIME',time.time()-t0))
    for o in rows[::max(1,len(rows)//7)]+rows[-1:]: print('   n1 %6.2f  g0 %.4f  |Cas|/M4^4 1e%.3f  dV per 8 in g %.3e  lowest eig/D %.3g'%(o['n1'],o['g0'],np.log10(o['cas']),8*o['slope'],o['ev']))
    c=[(o['slope']*((r-o['g0'])%8),o['n1'],o['g0'],o['g0']+(r-o['g0'])%8) for o in rows for r in res]; c.sort()
    print('   smallest positive energies (linear in g):',[('%.2e'%a,'n1=%.2f'%b,'|g_eff|=%.0f'%e) for a,b,_,e in c[:4]])
