"""5 low waves into 3 upper waves. Exact interval checks with the same integer arithmetic."""
from vertex import iv, I, S
from itertools import product
M=iv(7)/5
h=iv(34*34*21)/(15*15*25)-2
ratio=(h-(h*h-4).sqrt())/2
m=M*ratio
a=(45*(M+m)/(34*M*m)).sqrt()
c=a*5/3
print("5 to 3: lighter mass, low and high squares",m,a*a,c*c)
assert m.l>S//2 and m.h<M.l
for x in [a,c]:
    test=(5-M*x*x)*(5-m*x*x)-4
    assert test.l<=0<=test.h
def vec(w):return (iv(1),(5-M*w*w)/2)
U={(1,0):vec(a),(0,1):vec(c)}
def src(p,q):
    b=[iv(0),iv(0)]
    for i,j in U:
        for x,y in U:
            z=p-i-x,q-j-y
            if z in U:
                for t in (0,1):b[t]+=U[i,j][t]*U[x,y][t]*U[z][t]
    return b
for degree in [3,5]:
    for p,q in product(range(6),range(4)):
        if p+q!=degree:continue
        x,y=src(p,q)
        w=p*a-q*c
        A=5-M*w*w;B=5-m*w*w;D=A*B-4
        print(p,q,"det",D)
        U[p,q]=(-(B*x+2*y)/D,-(2*x+A*y)/D)
x,y=src(5,2)
V=-(x+y*vec(c)[1])
print("5 to 3 vertex",V)
assert V.l*V.h>0
