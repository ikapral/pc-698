"""Diagnostics only. All mode indices printed here start at 1."""
import numpy as np
x=np.loadtxt('pairs.txt')/1e18
w=np.sqrt(x[:,0]);f=x[:,1:];n=len(w)
B=.75*(2-np.eye(n))*((f*f)@(f*f).T)/np.outer(w,w)
J=(np.arange(n)<20)*201/(20*w)
def vec(i,j,k):
    d=np.zeros(n);d[[i,j,k]]=[3,-4,1];return d
a,b,c=0,17,126
d=vec(a,b,c)
S=d@B@J;k=d@B@d
V=-.000277247146285
G=-V/((2*w[b])**2*(2*w[a])**1.5*np.sqrt(2*w[c]))
A=G*J[a]**1.5*J[b]**2
Om=(A*A*abs(k))**(1/3)
q0=(4*A/abs(k))**(2/3)
print('D0, S1, kappa, Gamma, A, Omega*, qpeak coeff, Epeak coeff, tpeak coeff',d@w,S,k,G,A,Om,q0,w[c]*q0,3.85524259/(2*Om))
assert abs(d@w)<1e-12 and .06663<S<.07027 and -.01990<k<-.01972
assert 2.14079<x[a,0]<2.14081 and 2.74577<x[b,0]<2.74579 and 5.01184<x[c,0]<5.01185
trials=sorted((abs(3*w[i]-4*w[j]+w[l]),i,j,l) for i in range(20) for j in range(20) for l in range(99,n) if i!=j and (i,j,l)!=(a,b,c))
print('number of other links tested',len(trials))
for gap,i,j,l in trials[:3]:
    e=vec(i,j,l);r=e@B@d
    print('link, signed gap, shift, cross curvature, cross shift at peak coeff',i+1,j+1,l+1,e@w,e@B@J,r,r*q0)
# Upper band weights for the one-channel limit, uniform detuning quadrature
from slow import plateau,leg,U,orbit
def power(n):
    x,w=leg(n);res=0.
    for sign,edge in ((-1,2*U),(1,U)):
        for t,wt in zip(x,w):
            y=t*edge
            _,mean=orbit(y,sign,n)
            res+=wt*edge*mean**4*(2/y**2-sign*y)
    return res
L=[float(power(j)) for j in (80,160,320,640)]
print('integral of fourth power of orbit mean',L)
assert abs(L[-1]-L[-2])<0.0001

