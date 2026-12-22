"""Did the discrete paths of follow.py and follow_guarded.py step over a zero of b (sign change of b(w_t+eta) between neighbouring points, or an even hop: both zeros of b crossed at once)?
A link at angle w in sector eta lives on one of the arcs of the circle without the zeros of b; the arc index must not change along the path."""
import numpy as np,glob,re
for f in sorted(glob.glob('free_*.npy')+glob.glob('guarded_*.npy')):
    Ns,m,L=re.findall(r'(?:free|guarded)_(\d+)_([\d.]+)_(\d+)_\d+\.npy',f)[0]; Ns=int(Ns); m=float(m); P=np.load(f); k=2-m; hops=[]
    if abs(k)<=1:
        z=np.arccos(k); Z=np.sort(np.mod([s*z-2*np.pi*j/Ns for j in range(Ns) for s in (1,-1)],2*np.pi)); 
        for i in range(len(P)-1):
            for t in range(P.shape[1]):
                a,b=P[i,t],P[i+1,t]; lo,hi=min(a,b),max(a,b); n=sum(int(np.floor((hi-x)/(2*np.pi))-np.floor((lo-x)/(2*np.pi))) for x in Z)
                if n: hops.append((i,t,n))
    print(f,'points',len(P),'zeros of b crossed:',len(hops),hops[:6])
