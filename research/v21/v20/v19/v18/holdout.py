"""Independent fixed gate: among a < b < c with b^2<=2.82, c^2>=4.99
does any satisfy |4b-3a-c|<0.001? Dirichlet boxes, 100000 trials, iid U(.5,1.5).
One-sided exact 95% upper limit. No other cutoffs selected from this sample."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.stats import beta
R=100000;n=57;gap=.001
rng=np.random.default_rng(180023698)
hits=[];best=np.inf
for x in range(R):
    m=rng.uniform(.5,1.5,n)
    e=eigh_tridiagonal(5/m,-1/np.sqrt(m[:-1]*m[1:]),eigvals_only=True,lapack_driver='sterf')
    u=np.sqrt(e[e<=2.82]);z=np.sqrt(e[e>=4.99])
    if len(u)<2 or len(z)==0:continue
    if 4*u[-1]-3*u[0]<z[0]-max(best,gap):continue
    i,j=np.triu_indices(len(u),1)
    d=np.abs((4*u[j]-3*u[i])[:,None]-z)
    h,k=np.unravel_index(d.argmin(),d.shape)
    best=min(best,d[h,k])
    if d[h,k]<gap:hits.append((x,int(i[h]),int(j[h]),int(k+n-len(z)),float(d[h,k])))
print("fixed test 2.82 4.99 0.001, n=57, RNG PCG64 seed 180023698")
print("nearest",best,"number",len(hits),"total",R,"p-hat",len(hits)/R)
print("one-sided 95% upper",beta.ppf(.95,len(hits)+1,R-len(hits)))
print("hits by sample, zero-based indices, absolute defect",hits)
