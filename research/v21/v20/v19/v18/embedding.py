"""Boundary stress test of the v17 witness. Fixed diagonal; only two off-diagonals change."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
import csv
from pathlib import Path
C=57; ids=[0,17,56]; seed=6981801
center=np.full(C,1.499);center[1::2]=1.30696226786426429
def op(m):
    return 5/m,-1/np.sqrt(m[1:]*m[:-1])
E,V=eigh_tridiagonal(*op(center));ref=V[:,ids]
w0=np.sqrt(E[ids]);det=np.array([-3.,4.,-1.])
print("central",w0*w0,"detuning",w0@det,"relative endpoint norm",np.linalg.norm(ref[[0,-1]],axis=0))
assert abs(w0@det)<1e-12
rng=np.random.default_rng(seed);rows=[]
for B,reps in [(57,256),(171,128)]:
    N=2*B+C
    for i in range(reps):
        m=np.r_[rng.uniform(.5,1.5,B),center,rng.uniform(.5,1.5,B)]
        a,b=op(m)
        for t in (0.,.1,.5,1.):
            bonds=b.copy();bonds[[B-1,B+C-1]]*=t
            e,U=eigh_tridiagonal(a,bonds)
            P=abs(ref.T@U[B:B+C])**2
            assert np.max(abs(P.sum(axis=1)-1))<2e-10
            j=P.argmax(axis=1);assert len(set(j))==3
            w=np.sqrt(e[j]);d=w@det;ol=P[np.arange(3),j]
            if t==0:assert min(ol)>.9999999 and abs(d)<1.e-11
            residual=np.sqrt(np.maximum(0,(P*(e[None,:]-E[ids,None])**2).sum(1)))
            exact=t*np.hypot(b[B-1]*ref[0],b[B+C-1]*ref[-1])
            assert max(abs(exact-residual))<1e-10
            prepared=bool(max(j[:2])<N//10 and j[2]>=N//2-1)
            rows.append([N,i,t,*j,*ol,d,*w,prepared,*residual])
with open("embedding.csv","w",newline="") as f:
    out=csv.writer(f);out.writerow("N sample coupling a0 b0 c0 overlap_a overlap_b overlap_c signed_delta a b c rank_gate res_a res_b res_c".split())
    out.writerows(rows)
for N in [171,399]:
    for t in [0,.1,.5,1]:
        arr=np.array([r for r in rows if r[0]==N and r[2]==t],float)
        d=abs(arr[:,9]);m=arr[:,6:9]
        print(N,t,len(d),"q10 med q90 abs delta",np.round(np.quantile(d,[.1,.5,.9]),9),"matches <1e-3,1e-5",np.sum(d<1e-3),np.sum(d<1e-5),"med overlaps",np.round(np.median(m,0),5),"rank_gate",int(arr[:,13].sum()),"min abs",d.min())

