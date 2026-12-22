"""Section 4: the minima next to the crossings of crossings_*.json (made by crossings.py). Argument: which part.
smallest  the four smallest positive energies, solved directly at whole-number fluxes with the full grid, in the sign combination that the quantization of [1] allows
others    the same for n2 = 2, for the other flux class with n2 = 4/3, and for k = 2
spacing   the step in V per 8 in g, in units of M_4^4 and in parts per million of |Cas|; the smallest energy expected if the offsets were random
window    the largest g with a de Sitter minimum at five values of n1, and the number of minima by interpolation
random S N I   N random starts (seed S) at the I-th value of n1: which solutions with V = 0 are found"""
import sys, json, numpy as np, vref, crossings as S
from vref import units
part=sys.argv[1]; load=lambda f: json.load(open('crossings_%s.json'%f)); R=load('1_1_1')
def sgn(N1,N2,g):                               # sign of g_eff for n1,n2>0 that lies in the allowed class g_eff = -2 b1 b2 mod 8
    b=lambda N:next(x for x in range(-11,12,2) if (N-5*x)%6==0 and ((N-5*x)//6)%2); c=(-2*b(N1)*b(N2))%8
    return [s for s in (1,-1) if (s*g)%8==c]
def near(rows,res): return sorted((o['slope']*((r-o['g0'])%8),i,round(o['g0']+(r-o['g0'])%8)) for i,o in enumerate(rows) for r in res)     # linear estimate of V, row, |g_eff|
if part=='smallest':
    print('published sector: n1=n2=2/3, |g_eff|=79966, allowed sign',sgn(1,1,79966),'([1] has +)')
    vref.LT=np.linspace(-10.5,7.5,170); vref.DT=vref.LT[1]-vref.LT[0]; vref.JS=np.arange(90)+.5
    for a,i,g in near(R,(2,6))[:4]:
        o=R[i]; N1=round(o['n1']*1.5)
        for s in sgn(N1,1,g):
            z,E,D,G,H,_=vref.relax(np.r_[np.log(o['L']),o['d']],2/3*N1,2/3,float(s*g),1.,it=6,tol=1e-9); ev=np.linalg.eigvalsh(H)
            print('n1=%d/3 n2=2/3 g_eff=%+d: V/M4^4 = %.3e (linear estimate %.3e), |Cas| %.3e, force left %.0e, lowest eigenvalue/D %.3f, lengths'%(2*N1,s*g,E*units(z,D),a,units(z,D),np.abs(G).max(),ev[0]),' '.join('%.4g'%x for x in np.exp(z[:7])),flush=True)
if part=='others':
    for f,res in (('3_1_1',(2,6)),('1_0_1',(4,)),('1_1_2',(2,6))):
        Q=load(f); c=near(Q,res); print('n2=%.3f k=%g, %d crossings; smallest by linear estimate:'%(Q[0]['n2'],Q[0]['k'],len(Q)),['%.3e n1=%.3f |g|=%d'%(a,Q[i]['n1'],g) for a,i,g in c[:3]])
        a,i,g=c[0]; o=Q[i]
        for s in (1,-1):
            zz,E,DD,G,H,_=vref.relax(np.r_[np.log(o['L']),o['d']],o['n1'],o['n2'],float(s*g),o['k'],it=8); print('    direct, g=%+d: V/M4^4 %.4e, force left %.0e, lowest eigenvalue/D %.3f'%(s*g,E*units(zz,DD),np.abs(G).max(),np.linalg.eigvalsh(H)[0]))
if part=='spacing':
    st=np.array([8*o['slope'] for o in R]); cas=np.array([o['cas'] for o in R]); i=st.argmin(); p=st/cas*1e6
    print('%d values of n1 from %.3f to %.3f, g0 from %.2f to %.2f'%(len(R),R[0]['n1'],R[-1]['n1'],R[0]['g0'],R[-1]['g0']))
    print('step of V per 8 in g: smallest %.3e at n1=%.2f; in parts per million of |Cas| from %.1f to %.1f'%(st[i],R[i]['n1'],p.min(),p.max()))
    print('expected smallest positive energy for random offsets, 1/sum(2/step): %.3e'%(1/np.sum(2/st))); print('smallest |Cas|/M4^4 on the list 1e%.3f, largest 1e%.3f'%(np.log10(cas.min()),np.log10(cas.max())))
if part=='window':                              # raise g until the minimum disappears
    S.lean(); x=[]; w=[]
    for j in (0,50,100,150,190):
        o=R[j]; z=np.r_[np.log(o['L']),o['d']]; g=o['g0']; h=g*2e-3; V=0
        while h>g*1e-5:
            y,E,D,G,H,_=vref.relax(z,o['n1'],o['n2'],g+h,1.,it=10,tol=1e-8); ev=np.linalg.eigvalsh(H)
            if np.abs(G).max()<1e-7 and ev[0]>0 and np.max(np.abs(y[:7]-z[:7]))<.4: z=y; g+=h; V=E*units(z,D)
            else: h/=2
        x.append(o['n1']); w.append(2*(g-o['g0'])/8); print('n1=%.2f: de Sitter minima for |g_eff| from %.1f to %.1f, %.1f allowed values, both classes; highest V/M4^4 %.2e'%(o['n1'],o['g0'],g,w[-1],V),flush=True)
    n=np.interp([o['n1'] for o in R],x+[R[-1]['n1']+4/3],w+[0]); print('interpolated and summed over the %d values of n1: %.0f minima, %.1f for each of the %d crossings'%(len(R),n.sum(),n.sum()/len(R)/2,2*len(R)))
if part=='random':
    S.lean(); rng=np.random.default_rng(int(sys.argv[2])); n=int(sys.argv[3]); o=R[int(sys.argv[4])]; z0=np.r_[np.log(o['L']),o['d']]; seen={}; bad=0
    for _ in range(n):
        w=rng.choice([.3,.8,1.6]); z=z0.copy(); z[1:7]+=rng.normal(0,w,6); L=np.exp(z); z[0]=np.log(L[4]**2*L[2]*L[3]*L[6]/(2*vref.q*L[1])); g=o['g0']*np.exp(rng.normal(0,w))
        try: y,p,D,ev,T,sl,m=S.newton(z,[g,o['n1'],o['n2'],1.],it=40)
        except Exception: bad+=1; continue
        if m<1e-7 and np.all(np.abs(y[7:])<.5): k=(round(float(p[0]),2),round(float(ev[0]),3),round(float(np.log10(units(y,D))),2)); seen[k]=seen.get(k,0)+1
        else: bad+=1
    print('n1=%.2f seed %s: %d random starts, %d converged; solutions (g0, lowest eigenvalue/D, log10|Cas|) and how often:'%(o['n1'],sys.argv[2],n,n-bad),seen,'; on the list g0 = %.2f'%o['g0'])
