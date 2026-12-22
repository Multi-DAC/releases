"""Lemma 7(a): some word has a derivative of full rank 3 N_s. Left-translated derivative Ad(T(u_1..u_{t-1}))^-1 zeta(u_t) in sl2^N_s, zeta = S^-1 S' (S normalised by |b|), at one random word of 3 N_s + 3 links in J.
50 digits; rank by elimination with full pivoting; printed: rank/3N_s, last accepted pivot, first rejected pivot (relative). Control that must FAIL: m = 2 (k = 0) with even N_s, where the sectors eta and eta+pi are equivalent."""
import sys,random; from mpmath import mp,mpf,matrix,cos,sin,pi
mp.dps=50
def Sb(a,m): b=2-m-cos(a); s=sin(a); c=cos(a); sg=1 if b>0 else -1; q=abs(b); S=[[1/q,-s/q],[-s/q,(b*b+s*s)/q]]; D=[[-sg*s/q**2,-c/q+s*sg*s/q**2],[0,(2*b*s+2*s*c)/q-(b*b+s*s)*sg*s/q**2]]; D[1][0]=D[0][1]; return S,D,b
mul=lambda A,B:[[sum(A[i][k]*B[k][j] for k in (0,1)) for j in (0,1)] for i in (0,1)]
inv=lambda A:(lambda d:[[A[1][1]/d,-A[0][1]/d],[-A[1][0]/d,A[0][0]/d]])(A[0][0]*A[1][1]-A[0][1]*A[1][0])
def rank(Ns,m,seed):
    rnd=random.Random(seed); e=[2*pi*j/Ns for j in range(Ns)]; T=[[[mpf(1),mpf(0)],[mpf(0),mpf(1)]] for _ in e]; R=[]
    while len(R)<3*Ns+3:
        a=mpf(rnd.uniform(0,6.283185))
        if min(abs(Sb(a+x,m)[2]) for x in e)<mpf('.02'): continue
        r=[]
        for j,x in enumerate(e):
            S,D,_=Sb(a+x,m); z=mul(inv(T[j]),mul(mul(inv(S),D),T[j])); assert abs(z[0][0]+z[1][1])<mpf(10)**-30*(1+abs(z[0][1])+abs(z[1][0])+abs(z[0][0])); r+=[z[0][0],z[0][1],z[1][0]]; T[j]=mul(S,T[j])
        n=max(abs(q) for q in r); R.append([q/n for q in r])
    piv=[]
    for _ in range(3*Ns):
        i,j=max(((i,j) for i in range(len(R)) for j in range(3*Ns)),key=lambda t:abs(R[t[0]][t[1]])); p=R[i][j]; piv.append(abs(p))
        if p==0: break
        row=R.pop(i); R=[[q-r[j]/p*w for q,w in zip(r,row)] for r in R]
    rk=sum(q>mpf(10)**-28 for q in piv); return rk,piv[rk-1],piv[rk] if rk<len(piv) else None
for w in sys.argv[1:]:
    m=2-mp.sqrt(2) if w=='a' else (2+mp.sqrt(2) if w=='b' else mpf(w)); o=[]
    for Ns in (1,2,3,4,5,6,8): rk,p,q=rank(Ns,m,11); o.append('%d: %d/%d %s%s'%(Ns,rk,3*Ns,mp.nstr(p,1),'' if q is None else ' (next %s)'%mp.nstr(q,1)))
    print('m',mp.nstr(m,5),'| N_s: rank/3N_s, last pivot |','; '.join(o),flush=True)
