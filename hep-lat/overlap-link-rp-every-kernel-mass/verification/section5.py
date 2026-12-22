"""Numbers of Sections 4.2, 4.3 and 7 of the paper, from the paper's definitions: the full operator on 2L x N_s, antiperiodic in time, periodic in space. Batched over crossing links. Parts: A B C D (argument)."""
import numpy as np, sys
from concurrent.futures import ProcessPoolExecutor
g0=np.array([[0,1],[1,0]],complex); g1=np.array([[0,-1j],[1j,0]]); I=np.eye(2); pi=np.pi
def detD(al,U0,m):
    """al: (N,Ns) space-link angles; U0: (batch,N,Ns) temporal-link angles, seam sign added on the last time link"""
    N,Ns=al.shape; n=2*N*Ns; X=np.zeros((len(U0),n,n),complex); ix=lambda t,x:2*((t%N)*Ns+x%Ns)
    for t in range(N):
        for x in range(Ns):
            i,j=ix(t,x),ix(t,x+1); X[:,i:i+2,i:i+2]+=(2-m)*I
            U=np.exp(1j*al[t,x]); X[:,i:i+2,j:j+2]+=-.5*(I-g1)*U; X[:,j:j+2,i:i+2]+=-.5*(I+g1)*np.conj(U)
            j=ix(t+1,x); h=(np.exp(1j*U0[:,t,x])*(-1 if t==N-1 else 1))[:,None,None]
            X[:,i:i+2,j:j+2]+=-.5*(I-g0)*h; X[:,j:j+2,i:i+2]+=-.5*(I+g0)*np.conj(h)
    a,s,b=np.linalg.svd(X); return np.linalg.det((np.eye(n)+a@b)/2).real, s[:,-1].min()
ring=lambda u,v: np.r_[np.array(u,float)[::-1],np.array(v,float)]
def one(z):
    """log of the product over the N_s momenta of the one-site determinant, for each Phi"""
    u,v,m,Ns,nP=z; r=ring(u,v); P=2*pi*(np.arange(nP)+.5)/nP; U0=np.zeros((nP,len(r),1)); U0[:,-1,0]=P; s=0
    for k in range(Ns): s=s+np.log(np.maximum(detD((r+2*pi*k/Ns)[:,None],U0,m)[0],1e-300))
    return s
def logr(uv,uu,vv):
    f=lambda a:(a.max()+np.log(np.mean(np.exp(a-a.max())))); return 2*f(uv)-f(uu)-f(vv)
def batch(ex,J):
    Z=[(x,y,m,Ns,nP) for u,v,m,Ns,nP in J for x,y in ((u,v),(u,u),(v,v))]; R=list(ex.map(one,Z,chunksize=1)); return [logr(*R[3*i:3*i+3]) for i in range(len(J))]
if __name__=="__main__":
    w=sys.argv[1]
    with ProcessPoolExecutor(5) as ex:
        if w=="A":
            u,v=(0,.2,0,0),(0,0,.2,0); Ns=list(range(1,201))[::-1]; r=batch(ex,[(u,v,.5,n,32) for n in Ns]); d=dict(zip(Ns,r))
            print("smooth pair, 8 x N_s, m=0.5, 32 angles: log r_inf > 0 at",sum(x>0 for x in r),"of 200; smallest",min(r),"at",min(d,key=d.get),"; largest",max(r),"at",max(d,key=d.get)); print({n:round(d[n],6) for n in (1,4,8,32,64,127,128,160,200)})
            c=batch(ex,[(u,v,.5,n,64) for n in (1,4,32,64,127,160,200)]); print("64 angles:",dict(zip((1,4,32,64,127,160,200),[round(x,6) for x in c])))
            print("one space site, m=0.7: r =",np.exp(batch(ex,[(u,v,.7,1,64)])[0]))
        if w=="B":
            for nP in (64,128): print("rough pair (0,pi,0),(0,0,0), 6 x N_s, m=1,",nP,"angles: log r_inf",dict(zip((8,16,27,53,90,160),[round(x,3) for x in batch(ex,[((0,pi,0),(0,0,0),1.,n,nP) for n in (8,16,27,53,90,160)])])))
            print("6x2 limit r_inf:",np.exp(batch(ex,[((pi,0,pi),(pi,)*3,1.,2,64)])[0]))
            print("one space site, m=1, (pi,0..0,pi),(pi..pi): r =",{L:round(float(np.exp(x)),4) for L,x in zip((3,4,5,6,16),batch(ex,[((pi,)+(0,)*(L-2)+(pi,),(pi,)*L,1.,1,32) for L in (3,4,5,6,16)]))})
    if w in "CD":
        g=int(sys.argv[2]); a=2*pi*(np.arange(g)+.5)/g; G=np.stack(np.meshgrid(a,a,a,indexing="ij"),-1).reshape(-1,3); B=np.array([0,1,2,4,8,16.])
        U0=np.zeros((len(G),6,2)); U0[:,2,0]=G[:,0]; U0[:,5,0]=G[:,1]; U0[:,5,1]=G[:,2]      # alpha_0-alpha_1, gamma_0, gamma_1; alpha_1 = 0 by a gauge transformation
        S=2*(1-np.cos(G[:,0]))+2*(1-np.cos(G[:,1]-G[:,2])); q=[]
        for x,y in (((pi,0,pi),(pi,)*3),((pi,0,pi),)*2,((pi,)*3,)*2):
            al=np.repeat(ring(x,y)[:,None],2,1); d=np.concatenate([detD(al,U0[i:i+4000],1.)[0] for i in range(0,len(G),4000)]); q.append([np.average(d,weights=np.exp(-b*S)) for b in B])
        q=np.array(q); print(f"6x2, m=1, grid {g}^3, r at beta {B.astype(int).tolist()}:",np.round(q[0]**2/(q[1]*q[2]),4))
