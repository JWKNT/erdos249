"""Rational audit of redirection on both original parities."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import factorial

den=10**14
K=F('1.066')
scale=F('3.39464')

# Probability beta of the quiet atom in one raw column.
ln=sum(F(2,(2*i+1)*3**(2*i+1)) for i in range(25))
def expm(x,n):
    return sum((-x)**j/factorial(j) for j in range(n+1))
L=10**16
bl=F(int(L*expm(1/(16*ln),17)),L)
bh=F(1+int(L*expm(1/(16*(ln+F(1,3**50))),18)),L)
assert bl>F('.91') and bl<bh<1

def audit(case,target):
    levels=[(1,1),(2,1),(1,2),(2,2)]
    if case=='core':
        levels.extend([(3,2),(2,3),(3,3)])
    U=len(levels)
    levels.extend([(1,0),(0,1),(0,0)])
    J=len(levels)
    lo=[F(0)]*J
    hi=[F(0)]*J
    for x in product(range(2),repeat=6):
        quiet=[x[k]*x[k+1] for k in range(5)]
        def grade(k):
            value=quiet[k]+quiet[k+1]
            if case=='core' and value==2 and quiet[k-1]*quiet[k+2]:
                value+=1
            return value
        i=levels.index((grade(2),grade(1)))
        assert quiet[2]==(i<U)
        count=sum(x)
        lo[i]+=bl**count*(1-bh)**(6-count)
        hi[i]+=bh**count*(1-bl)**(6-count)
    assert min(lo)>F('.005')
    data=Path(__file__).with_name(f'paired_intact_redirect_{case}.csv').read_text().splitlines()
    w,*q=([F(int(z),den) for z in row.split(',')] for row in data[:4])
    assert len(w)==(3 if case=='base' else 4)
    assert all(len(t)==2*U and min(t)>=0 for t in q)
    def norm(m,p):
        return sum(m[i]*w[levels[i][p]] for i in range(J))
    wlo,whi=norm(lo,0),norm(hi,0)
    assert wlo==norm(lo,1) and whi==norm(hi,1)
    assert 1-F(1,10**10)<wlo<=whi<1+F(1,10**10)
    assert min(w)/whi>F('.48') and max(w)/wlo+F('.396')/bl**2<F('4.07')
    qlo=[sum(z*lo[i//2] for i,z in enumerate(t))/(2*K) for t in q]
    qhi=[sum(z*hi[i//2] for i,z in enumerate(t))/(2*K) for t in q]
    assert min(qlo)>1-F(1,10**10) and max(qhi)<1+F(1,10**10)

    def edge(i,j,p):return 2*(i*J+j)+p
    def decode(e):return e//(2*J),(e//2)%J,e%2
    a=[F(0)]*(2*J*J)
    for row in data[4:]:
        target_edge,f,g,h,c=map(int,row.split(','))
        edges=[target_edge,f,g,h]
        assert c>0 and min(edges)>=0 and max(edges)<len(a)
        i,j,p=decode(target_edge)
        v,y,r=decode(f)
        l,m,t=decode(g)
        w0,z,s=decode(h)
        assert p==r^t^s
        assert ((v,y,w0,z)==(i,l,j,m) or (v,y,w0,z)==(l,i,m,j))
        a[target_edge]+=F(c,den)
        for e in (f,g,h):
            a[e]-=F(c,den)

    for i,j,p in product(range(J),range(J),range(2)):
        c=w[levels[i][p]]/whi if j<U else 0
        if i>=U and j<U:
            c-=q[i-U][2*j+p]/qlo[i-U]
            assert c>0
        lower=min((c-target/scale)*x*y/2 for x in (lo[i],hi[i]) for y in (lo[j],hi[j]))
        a[edge(i,j,p)]+=lower
    assert min(a)>0,(case,float(min(a)),decode(a.index(min(a))))
    print(case,len(data)-4,'paths, minimum slack',float(min(a)))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run with assertions enabled')
    audit('base',F('1.62928'))
    audit('core',F('1.63374'))
