"""Independent exact check. Units M0=1, frequency a scaled to 1."""
from sympy import Matrix, Rational as Q, sqrt, symbols, expand, simplify
from math import cos, sin, sqrt as sq, pi
r=(13-sqrt(105))/8
w=1+1/r
def L(t):
    return Matrix([[5-w*t*t,-2],[-2,5-r*w*t*t]])
u=L(1).nullspace()[0]
v=L(2).nullspace()[0]
u=u/u[0];v=v/v[0]
p,q=symbols('p q')
F=p*u+q*v
cube=F.applyfunc(lambda x:expand(x**3))
def extract(X,i,j):
    return X.applyfunc(lambda x:simplify(expand(x).coeff(p,i).coeff(q,j)))
G=Matrix([0,0])
for i in [1,2,3]:
    j=3-i
    K=L(i-2*j)
    print("det",i,j,simplify(K.det()))
    G-=p**i*q**j*K.inv()*extract(cube,i,j)
F5=3*(F.multiply_elementwise(F)).multiply_elementwise(G)
Pc=simplify(v.dot(extract(F5,4,1)))
Pa=simplify(u.dot(extract(F5,3,2)))
print("Pc",Pc,"Pa",Pa)
assert simplify(Pa-2*Pc)==0
assert simplify(Pc+(133835+5655*sqrt(105))/57344)==0

# Check stationary-vs-transverse derivative at P=pi
def freq(k,m):return sq((5-2*cos(k))/m)
def split(P,q,m):return (freq(P/2+q,m),freq(P/2-q,m))
def secondary(P,q,m):return (freq(P/2+pi+q,m),freq(P/2-pi-q,m))
def defect(P,q,v,m):return sum(split(P,q,m))-sum(secondary(P,v,m))
h=1.e-6
worst=0
for m in [.501,.7,1.,1.29,1.499]:
 for q in [.12,.4,.7,1.,1.4]:
    x,y=split(pi,q,m)
    ds=(defect(pi+h,q,q,m)-defect(pi-h,q,q,m))/(2*h)
    du=(defect(pi,q,q+h,m)-defect(pi,q,q-h,m))/(2*h)
    exp=(1/x+1/y)/(1/x-1/y)
    worst=max(worst,abs(-ds/du/exp-1))
print("max relative derivative discrepancy",worst)
assert worst<1.e-6
