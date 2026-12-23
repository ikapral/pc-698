"""Explore deterministic candidates only, not a probability sample."""
import numpy as np
from scipy.optimize import least_squares
def data(m,d):
    n=len(m)
    K=5*np.eye(n)-np.eye(n,k=1)-np.eye(n,k=-1)
    l,u=np.linalg.eigh(K/np.sqrt(np.outer(m,m)))
    w=l**.5
    F=u/np.sqrt(m[:,None])
    B=.75*(2-np.eye(n))*((F**2).T@F**2)/np.outer(w,w)
    i=np.repeat(np.arange(n),np.abs(d))
    C=np.prod(F[:,i],axis=1).sum()
    return np.array([w@d,d@B@d]),C,w,B
if __name__=='__main__':
    rng=np.random.default_rng(20261223)
    for n in range(3,10):
        for i,j,r in [(0,1,n-2),(0,1,1),(0,n-2,n-2)]:
            d=np.zeros(n,int);d[i]=d[-1]=1;d[j]-=1;d[r]-=1
            for it in range(30):
                m=rng.uniform(.51,1.49,n).round(3)
                ix=rng.choice(n,size=2,replace=False)
                def fun(x):
                    a=m.copy();a[ix]=x
                    return data(a,d)[0]
                res=least_squares(fun,m[ix],bounds=(.505,1.495),gtol=1.e-13,ftol=1.e-13,xtol=1.e-13,max_nfev=45)
                if res.cost<1.e-21:
                    m[ix]=res.x
                    f,c,w,B=data(m,d)
                    if abs(c)>.005 and abs(np.linalg.det(res.jac))>.001:
                        print('n,d',n,d,'mass',list(map(float,m)),'ix',ix,'jac',res.jac,'coupling',c,'omega',w,'B',B,'Bd',B@d,flush=True)
                        raise SystemExit

