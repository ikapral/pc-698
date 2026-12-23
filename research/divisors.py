"""Integer bounds using the root cube of v20/flat.py. Run the contraction check first."""
from pathlib import Path
w=[int(t) for t in Path("v21/v20/root.txt").read_text().splitlines()[0].split()[2:]]
T=10**36
r=16;L=2*r+2
best=100*T;count=0
for i in range(-L,L+1):
    for j in range(abs(i)-L,L-abs(i)+1):
        m=L-abs(i)-abs(j)
        for k in range(-m,m+1,2):
            if k==i and j==-2*i:continue
            val=abs(i*w[0]+j*w[1]+k*w[2])-(abs(i)+abs(j)+abs(k))*10**18
            count+=1
            if val<best:
                best=val;arg=(i,j,k)
assert best>T//1000
print('order',r,'degree',L,'tested',count,'minimum lower bound numerator',best,'denominator',T,'attained for',arg,'approx',best/T)

