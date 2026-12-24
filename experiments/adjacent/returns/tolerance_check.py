"""Independent checks using exact 112-term sums and trial division."""
import csv
from functools import lru_cache
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions.")

def read(name):
    with (Path(__file__).parent/name).open() as file:
        for record in csv.DictReader(file,delimiter="\t"):
            yield {key:value if key in ("band","test","mode") else int(value) for key,value in record.items()}

def v2(x):
    assert x
    return (x & -x).bit_length()-1

primes=[]
for x in range(2,10101):
    for q in primes:
        if q*q>x: break
        if x%q==0: break
    if x==2 or q*q>x: primes.append(x)

@lru_cache(None)
def a(x):
    assert 5<=x<10100**2
    value=x
    for q in primes:
        if q*q>x: break
        if x%q==0:
            value-=value//q
            while x%q==0: x//=q
    if x>1: value-=value//x
    return value//2

F=112
D=1<<F
def inspect(q):
    X=1<<q["log2X"]
    R,d,K=q["R"],q["d"],q["K"]
    out=[]
    for k in "01":
        n,v,j=[q[u+k] for u in "nvJ"]
        if q["band"]=="core":assert 24*X<=v*10<n*10<=27*X
        else:assert 5*X<=2*v<2*n and n*100<=299*X
        assert j and (n-v)%4==0
        A=a(n)-a(v)
        assert A and 2*A==a(v+1)-a(n+1)
        p,t=[sum(a(x-i-1)<<i for i in range(64)) for x in (n,v)]
        P=p-t
        assert v2(p)==v2(t)<64 and v2(A)<R<=v2(P)<=61
        assert v2(2*P+A)==v2(A) and v2(4*P)==v2(P)+2
        if q["mode"]=="wide":
            assert 1<=v2(p)<=10 and j%2==0
            assert max(v2(a(z)) for z in (n,v,n+1,v+1))<10
        T=sum((a(n+i)-a(v+i))<<(F-i-1) for i in range(F))
        E=T-j*D
        assert abs(E)+n+F+1 < D//(2**d if q["test"]=="both" else 2)
        out.append((n,v,j,P,A,E))
    (n,v,j,P,A,E),(u,w,h,Q,B,G)=out
    assert len({n,v,u,w})==4 and u-n==w-v>0
    assert X<=K<=X+X//200
    r,l=n-1-K,v-1-K
    assert K+u-n+5<=l<r<=2*K+2
    assert (a(r)-a(l))%2
    assert abs((G-E)-q["scaled_error"]*(D>>32))+2*(u+F+1)<4*(D>>32)
    if q["test"]=="diff":
        assert (h-j) and (h-j)%2==0
        assert v2(B-A)<R<=v2(Q-P)<=61
        assert abs(G-E)+2*(u+F+1)<D>>d
        k=q["K4"]
        assert X<=k<=X+X//200 and k+5<=v-1-k<u-1-k<=2*k+2
        assert sum(a(x-1-k) for x in (n,v,u,w))%2
    return (n,v,u,w)

rows=list(read('tolerance-witness.tsv'))
ids={inspect(row) for row in rows}
key=lambda r:tuple(r[k] for k in ('band','log2X','R','mode','test','d'))
counts=list(read('tolerance.tsv'))
assert len(counts)==560 and len(set(map(key,counts)))==560
expected={key(q) for q in counts if q['gaps'] and q['d']>=(8 if q['test']=='both' else 10)}
assert expected==set(map(key,rows)) and len(expected)==len(rows)
for q in counts:
    assert 0<=q['nonzero']<=q['rows'] and 0<=q['split_gaps']<=q['gaps']<=q['copies']//2
    if q['test']=='diff':assert 2*q['rows']==q['copies']
    else:assert q['copies']<=q['rows']
    if q['band']=='core' and q['d']==3 and q['test']=='both' and q['R']>=4:
        assert tuple(q[k] for k in ('rows','gaps','copies','split_gaps'))=={
            4:(3678,24,48,22),5:(3444,16,33,16),6:(2309,10,20,10)}[q['R']]
print(len(counts),'rows,',len(rows),'witnesses,',len(ids),'distinct translated pairs')
