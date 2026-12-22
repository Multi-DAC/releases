"""Enclosures of a_n in exact rational arithmetic (no floating point in the bound).
A = C^T C is an integer matrix of determinant 1, so A^{-1} is an integer matrix. Q = rational guess for A^{-1/2}, symmetric, positive definite (exact LDL^T).
eps = |Q^2 - A^{-1}|_F ; |Q - A^{-1/2}| <= eps / lambda_min(A^{-1/2}) <= 3 eps  since |C| <= 3.
a_n = det(1 + T), T the corner of C A^{-1/2}; |C||Q - A^{-1/2}| <= 9 eps; |det(M+E) - det M| <= n |E| (|M|+|E|)^{n-1}, |M+E| <= 2."""
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=60
def det(M):
    M=[r[:] for r in M]; n=len(M); d=F(1)
    for i in range(n):
        p=next(k for k in range(i,n) if M[k][i]!=0)
        if p!=i: M[i],M[p]=M[p],M[i]; d=-d
        d*=M[i][i]
        for k in range(i+1,n):
            f=M[k][i]/M[i][i]
            for j in range(i,n): M[k][j]-=f*M[i][j]
    return d
def mul(A,B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def inv(A):
    n=len(A); M=[[F(x) for x in A[i]]+[F(int(i==j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        p=next(k for k in range(i,n) if M[k][i]!=0); M[i],M[p]=M[p],M[i]
        q=M[i][i]; M[i]=[x/q for x in M[i]]
        for k in range(n):
            if k!=i and M[k][i]!=0:
                f=M[k][i]; M[k]=[x-f*y for x,y in zip(M[k],M[i])]
    return [r[n:] for r in M]
def enclose(n):
    N=n+1
    C=[[F(0)]*N for _ in range(N)]                      # rows 1..n+1, columns 0..n
    for t in range(N):
        if t>0: C[t-1][t]=F(2)
        C[t][t]+=F(-1)
    A=mul([list(r) for r in zip(*C)],C); Ai=inv(A)
    assert det(A)==1 and all(x.denominator==1 for r in Ai for x in r)
    E,Q=mp.eigsy(mp.matrix([[int(x) for x in r] for r in A]))
    G=Q*mp.diag([1/mp.sqrt(e) for e in E])*Q.T
    q=[[F(int(mp.nint((G[i,j]+G[j,i])/2*mp.mpf(10)**45)),10**45) for j in range(N)] for i in range(N)]
    assert all(det([r[:k] for r in q[:k]])>0 for k in range(1,N+1))       # Sylvester: Q > 0
    R=mul(q,q); fr2=sum((R[i][j]-Ai[i][j])**2 for i in range(N) for j in range(N))
    eps=F(1)
    while eps*eps/100>=fr2: eps/=10
    assert eps*eps>=fr2
    V=mul(C,q); M=[[V[r-1][c]+(1 if r==c else 0) for c in range(1,n+1)] for r in range(1,n+1)]
    e=9*eps; d=det(M); err=n*e*(2+e)**(n-1)
    return d-err,d+err
B={n:enclose(n) for n in (1,2,4,5,6)}
for n,(lo,hi) in B.items(): print(n, mp.nstr(mp.mpf(lo.numerator)/lo.denominator,22), "half width %.1e"%float((hi-lo)/2))
lo,hi=lambda n:B[n][0],lambda n:B[n][1]
f=lambda x: mp.nstr(mp.mpf(x.numerator)/x.denominator,15)
g=lo(5)**4/(4**6*hi(2)**4); print("a5^4/(4^6 a2^4) >=",f(g),"  2x:",f(2*g),"  3x:",f(3*g), 2*g>1)
h=lo(5)**2/(hi(4)*hi(6)); print("a5^2/(a4 a6)   >=",f(h),"  squared:",f(h*h), h>1)
g=lo(6)**4/(4**8*hi(2)**4); print("8x1: 2 a6^4/(4^8 a2^4) >=",f(2*g), 2*g>1)
