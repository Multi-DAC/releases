"""Theorem 4, 4.2 and the large-beta value of 4.3: the explicit pairs with the full matrix, m = 1."""
from full import *
from math import comb
p=np.pi
a={2:3.25863240246377,4:12.8174713975369,5:25.4816251154773,6:50.4923164727504}
def r(u,v,m=1.0,n=64,Nf=1): return K(u,v,m,n,Nf)**2/(K(u,u,m,n,Nf)*K(v,v,m,n,Nf))
print("sym", K([p,0,p],[p,p,p],1.0)-K([p,p,p],[p,0,p],1.0))
for Nf in (1,2,3):
    print("Nf",Nf,"6x1 (pi,0,pi),(pi,pi,pi): r =",r([p,0,p],[p,p,p],Nf=Nf)," bound",comb(2*Nf,Nf)*(a[5]**4/(4**6*a[2]**4))**Nf)
    print("Nf",Nf,"8x1 (pi,0,0,pi),(pi)^4  : r =",r([p,0,0,p],[p]*4,Nf=Nf))
    print("Nf",Nf,"8x1 (pi,pi,0,0),(pi,pi,pi,0): r =",r([p,p,0,0],[p,p,p,0],Nf=Nf)," formula",(a[5]**2/(a[4]*a[6]))**(2*Nf))
for L in (3,4,5,6,8,10,12,16):
    print("L",L,"(pi,0..0,pi),(pi..pi): r =",round(r([p]+[0]*(L-2)+[p],[p]*L,n=32),6),"  K(v,v)=",round(K([p]*L,[p]*L,1.0,32),6))
print("max over Phi of det D, all links -1, L=3:",max(detD([p]*6,2*p*j/64,1.0)[0] for j in range(65)))
# two space sites, large beta: product over the momenta 0 and pi at the same Phi
def Kinf(u,v,m=1.0,n=64,Nf=1):
    s=0
    for j in range(n):
        ph=2*p*(j+.5)/n; q=1
        for k in (0,p): q*=detD(ring([x+k for x in u],[x+k for x in v]),ph,m)[0]
        s+=q**Nf
    return s/n
for Nf in (1,2,3):
    u,v=[p,0,p],[p,p,p]; print("Nf",Nf,"6x2 limit: r =",Kinf(u,v,Nf=Nf)**2/(Kinf(u,u,Nf=Nf)*Kinf(v,v,Nf=Nf)),"  bound",comb(4*Nf,2*Nf)/comb(2*Nf,Nf)*(a[5]**4/(4**6*a[2]**4))**Nf)
print("smallest singular value over Phi:",[round(min(detD(ring(x,y),2*p*j/64,1.0)[1] for j in range(65)),4) for x,y in (([p,0,p],[p,0,p]),([p,0,p],[p]*3),([p]*3,[p]*3),([p,p,0,0],[p,p,0,0]),([p,p,p,0],[p,p,p,0]))])
