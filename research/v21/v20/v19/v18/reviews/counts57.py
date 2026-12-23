"""Independent recount of the saved 57-site spectra and averaged Sturm brackets.
Usage from v18/reviews. NumPy only."""
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]/'v17'/'data'
E=np.load(root/'iid.npz')['e']
T=np.load(root/'tuned.npz')['e']
delta=abs(4*np.sqrt(T[:,17])-3*np.sqrt(T[:,0])-np.sqrt(T[:,-1]))
print("tuned",[(s,int((delta<=s).sum())) for s in [1e-4,5e-5,2e-5,1e-5,5e-6,2e-6,1e-6]])
for low,high in [(2.75,5.01),(2.82,4.99),(2.83,4.99)]:
    result=[]
    for e in E:
        a=np.sqrt(e[e<=low]);c=np.sqrt(e[e>=high])
        if len(a)<2 or not len(c):continue
        d=4*a[None,:]-3*a[:,None]
        # a>=b has no chance of reaching c in these windows. Preserve all pairs.
        result.append(np.min(abs(d[:,:,None]-c)))
    result=np.array(result)
    print("gate",low,high,float(result.min()),[int(sum(result<s)) for s in [.01,.001,.0001]])
def check(a,L,upper):
    # Reversed state sign for lower count. Each old state generates a flat interval.
    # Bincount is exact here because all summands are nonnegative integers and the total <2**53.
    D=200;W=2*a;mass=10**15
    lower=1000-3*a+int(not upper)
    idx=np.arange(-42000,42001,dtype=np.int64)
    t=idx.copy();t[42000]=1
    num=-D*D*np.sign(t)
    jump=num//abs(t) if upper else -((-num)//abs(t))
    jump[42000]=0
    start=jump+42000+lower
    p=np.zeros_like(t);p[42000]=mass;total=0
    for _ in range(L):
        count=np.bincount(start,p//W,minlength=len(t)).astype('int64').cumsum()
        p=count.copy();p[W:]-=count[:-W]
        p[41999 if upper else 42001]+=p[42000];p[42000]=0
        total+=int(p[:42000].sum())+(mass-int(p.sum()) if upper else 0)
    print("sturm",a,L,total)
    return total
assert check(275,256,True)==22498479627717471
assert check(282,512,False)==53942553243429823
assert check(283,256,False)==27588473410679696
