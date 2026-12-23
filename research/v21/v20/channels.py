"""Floating point W0 spectrum and change of the active dictionary. Not a proof of resonance."""
import numpy as np
from scipy.linalg import null_space,orth,eigh
x=np.loadtxt('v19/pairs.txt')/1e18
w=np.sqrt(x[:,0]);f=x[:,1:];n=len(w)
B=.75*(2-np.eye(n))*((f*f)@(f*f).T)/np.outer(w,w)
I=np.r_[0:20,99:n];L=B[np.ix_(I,I)]
Q=null_space(np.ones((1,len(I))))
G=np.zeros_like(L);G[:20,:20]=-2448;G[np.arange(20),np.arange(20)]=48450
G[20:,20:]=np.eye(102)*380;G[:20,20:]=G[20:,:20]=-19
v,R=eigh(Q.T@G@Q)
assert np.allclose(v,np.r_[np.full(101,380),2318,np.full(19,50898)])
Y=(R*np.sqrt(v))@R.T
e=np.linalg.eigvalsh(Y@(Q.T@L@Q)@Y)
assert (e<0).sum()==89 and min(abs(e))>.06536
print('nonzero W0 min,max,minabs',e.min(),e.max(),min(abs(e)))
np.savetxt('eigenvalues.csv',np.c_[np.arange(1,122),e,np.linalg.eigvalsh(Q.T@L@Q)],delimiter=',',header='rank,W0_nonzero_sorted,restricted_B_sorted',comments='')
V=np.eye(201)
R=sorted((abs(3*w[i]-4*w[j]+w[l]),i,j,l) for i in range(20) for j in range(20) for l in range(99,n) if i!=j)
print('prefix,maxgap,rank,neg,pos,minabs_Bs')
for h in (*range(1,11),20,50,100,200):
    A=np.array([3*V[i]-4*V[j]+V[k] for _,i,j,k in R[:h]]).T
    Z=orth(A)
    v=np.linalg.eigvalsh(Z.T@B@Z)
    print(h,R[h-1][0],len(v),sum(v<0),sum(v>0),min(abs(v)))
    if h<=10:
        X=A.T@B@A
        assert np.allclose(np.sign(np.linalg.eigvalsh(X)),np.sign(v))

from itertools import combinations
A=np.array([3*V[i]-4*V[j]+V[k] for _,i,j,k in R[:10]]).T
H=A.T@B@A;M=A.T@A
assert np.linalg.eigvalsh(M).min()>1.e-6
for k in range(1,11):
    values=[]
    for p in range(1,k+1):
        for z in combinations(range(k),p):
            j=np.ix_(z,z)
            vals=eigh(H[j],M[j],eigvals_only=True)
            values.append((min(abs(vals)),tuple(x+1 for x in z)))
    print('all subsets first',k,'count',len(values),'minabs,indices',*min(values))
