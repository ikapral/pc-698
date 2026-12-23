"""Independent spectral implementation using all ordered trees and SciPy."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from functools import lru_cache
from itertools import permutations
def spectrum(x):
    side=[1.06]*65+[.52]*7
    m=.975*np.array(side+[1.499,x]*28+[1.499]+side[::-1])
    val,U=eigh_tridiagonal(5/m,-1/np.sqrt(m[1:]*m[:-1]),lapack_driver='stev')
    W=U/np.sqrt(m[:,None])
    return val,W*np.sign(W[0])
def defect(x):
    eig,_=spectrum(x)
    return np.sqrt(eig[[0,17,126]])@[-3,4,-1]
t=brentq(defect,1.374,1.375,xtol=1.e-14)
val,F=spectrum(t)
a,b,c=np.sqrt(val[[0,17,126]])
print('parameter',t,'squared frequencies',a*a,b*b,c*c,'detuning',4*b-3*a-c,'derivative',(defect(t+1e-6)-defect(t-1e-6))/2e-6)
@lru_cache(None)
def trees(n):
    if n==1:return (None,)
    return tuple((l,m,r) for i in range(1,n-1,2) for j in range(1,n-i,2)
                 for l in trees(i) for m in trees(j) for r in trees(n-i-j))
def leaves(x):return 1 if x is None else sum(map(leaves,x))
gap={}
@lru_cache(None)
def eval_tree(tree,word):
    if tree==None:return F[:,0 if word=='a' else 17]
    s=0;z=1.
    for branch in tree:
        e=s+leaves(branch);z=z*eval_tree(branch,word[s:e]);s=e
    if len(word)==7:return -F[:,126]@z
    i,j=word.count('b'),word.count('a')
    denom=val-(i*b-j*a)**2;gap[i,j]=np.min(np.abs(denom))
    return -F@((F.T@z)/denom)
terms=[eval_tree(tree,word) for tree in trees(7) for word in sorted(set(''.join(p) for p in permutations('bbbbaaa')))]
print('gaps',gap)
print('terms',len(terms),'sum',sum(terms),'absolute sum',sum(map(abs,terms)))
assert len(terms)==420 and abs(sum(terms)+.000285301029575)<5e-13
assert abs(defect(t))<1e-12

