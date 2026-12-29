"""Exact rational checks of the twenty-bin certificate. Run with assertions on."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path

M=20
den=10**12
data=Path(__file__).with_suffix('.csv').read_text().splitlines()
c=F(int(data[0]),den)
x={j:[F(int(f),den) for f in line.split(',')] for j,line in zip('CR',data[1:3])}
assert 1<c<2
assert all(len(row)==M and min(row)>=0 for row in x.values())
assert sum(map(sum,x.values()))==M

log_lo=sum(F(2,(2*i+1)*3**(2*i+1)) for i in range(25))
def exp_sum(y,n):
    return sum((-y)**j/factorial(j) for j in range(n+1))
def interval(x):
    return exp_sum(x/log_lo,17),exp_sum(x/(log_lo+F(1,3**50)),18)
pl,ph=interval(F(1,8))
ul,uh=interval(F(3,16))
lo=dict(C=ul,R=pl-uh,D=1-ph)
hi=dict(C=uh,R=ph-ul,D=1-pl)
assert min(lo.values())>F('.07')
a=1-(1-ul)*c
b=a+c
k=F('1.066')
assert F('.577')<a and 1+uh*c+F('.396')/pl<F('2.835')
for j in x:
    assert max(x[j])/lo[j]<2 and k*max(x[j])/lo[j]<b

def idx(z):
    return ord(z)-97
charge={i+j+chr(h+97):hi[i]*hi[j] for i,j,h in product(lo,lo,range(M))}
def length(edge):
    return 2*M+1+2*idx(edge[2])
for row in data[3:]:
    old,signs,path,amount=row.split(',')
    mass=F(int(amount),den)
    assert mass>0 and 3<=len(signs)<=9 and len(signs)%2 and len(path)==3*len(signs)
    charge[old]-=mass
    v,total=old[0],0
    for n,sign in enumerate(signs):
        edge=path[3*n:3*n+3]
        i,j,h=edge
        assert sign in '+-'
        if sign=='-':
            i,j=j,i
        assert i==v
        v=j
        total+=(1 if sign=='+' else -1)*length(edge)
        charge[edge]+=mass
    assert v==old[1] and total==length(old)

g=F('3.39464')
ratios=[]
for edge,q in charge.items():
    i,j,h=edge
    if j=='D':
        assert q<=0,(edge,float(q))
        continue
    v={'C':a,'R':b,'D':b-k*x[j][idx(h)]/lo[j]}[i]
    gain=g*lo[i]*lo[j]*v
    assert gain>F('1.53541')*q,(edge,float(gain/q))
    if q>0:
        ratios.append(gain/q)
print('Paths',len(data)-3,'minimum ratio',float(min(ratios)))
