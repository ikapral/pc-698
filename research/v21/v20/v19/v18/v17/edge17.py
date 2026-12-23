import sys
sys.path.insert(0,"v16")
from sturm import certify
import numpy as np
certify(282,1,L=512,D=200,M=10**15)
e=np.load('data/iid.npz')['e']
for lo,hi in [(2.75,5.01),(2.82,4.99),(2.83,4.99)]:
    counts=np.zeros(3,dtype=int);nearest=np.inf
    for v in e:
        a=np.sqrt(v[v<=lo]);c=np.sqrt(v[v>=hi])
        if len(a)<2 or len(c)==0:continue
        if 4*a[-1]-3*a[0]-c[0]<-max(.01,nearest):continue
        i,j=np.triu_indices(len(a),1)
        x=np.min(abs((4*a[j]-3*a[i])[:,None]-c))
        nearest=min(x,nearest);counts+=x<np.array([.01,.001,.0001])
    print("gate",lo,hi,"counts",counts,"minimum",nearest)
