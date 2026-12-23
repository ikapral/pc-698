"""Integer lower and upper certificates for the averaged eigenvalue count."""
import numpy as np
from math import sqrt
def certify(a,sign,L=256,D=200,M=10**15):
    # a stands for 100*lambda. m bins give increments of 1/D. sign=1: upper pivots => lower count.
    width=a*D//100
    assert a*D==100*width and width%2==0 and sign in [-1,1]
    lo=5*D-3*width//2+(sign==1)
    H=D*D+8*D
    j=np.arange(-H,H+1,dtype=np.int64)
    t=j.copy();t[H]=1
    # ceil(-D^2/t) for larger pivots, floor(-D^2/t) otherwise
    inc=-(D*D//t) if sign==1 else (-D*D)//t
    inc[H]=0   # initial sentinel. Future zero pivots are shifted one grid step.
    begin=H+lo+inc
    assert begin.min()>=0 and begin.max()+width<2*H+2
    count=np.zeros(2*H+1,np.int64);count[H]=M
    total=0;lost=0
    for _ in range(L):
        q=count//width
        delta=np.zeros(2*H+2,np.int64)
        np.add.at(delta,begin,q);np.add.at(delta,begin+width,-q)
        count=delta.cumsum()[:-1]
        count[H+sign]+=count[H];count[H]=0
        assert count.min()>=0 and count.sum()<=M
        lost+=M-int(count.sum())
        total+=int(count[:H].sum())
    bound=total if sign==1 else total+lost
    print(a,sign,"sum bound",bound,"den",M,"block",L,"adjusted per site",(bound/M-sign)/(L), "lost",lost)
    if sign==1:assert 10*(bound-M)>L*M
    else:assert 10*(bound+M)<L*M
if __name__=="__main__":
    certify(283,1)
    certify(275,-1)
    for r in range(1,4):
        print(r,(r+1)*sqrt(2.83)-r*sqrt(2),(r+1)*sqrt(2.75)-r*sqrt(2))
    print("upper band edges",sqrt(4.95),sqrt(5.05))
