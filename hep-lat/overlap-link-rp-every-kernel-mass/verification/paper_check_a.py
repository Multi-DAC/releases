import numpy as np
def an(n):
    if n==0: return 1.
    C=np.zeros((n+1,n+1))
    for j in range(n+1):
        if j: C[j-1,j]=2
        C[j,j]=-1
    U,s,Vh=np.linalg.svd(C); V=U@Vh; T=V[:n,1:]; return np.linalg.det(np.eye(n)+T)
a=[an(n) for n in range(14)]
