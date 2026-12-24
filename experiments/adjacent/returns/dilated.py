"""Verify the two returns, every intermediate level and both odd pairings."""
from functools import lru_cache
from pathlib import Path


@lru_cache(None)
def phi(m):
    answer=m
    p=2
    while p*p<=m:
        if m%p==0:
            answer-=answer//p
            while m%p==0:
                m//=p
        p=3 if p==2 else p+2
    return answer-answer//m if m>1 else answer


def check(n,v,K,d,central,x,y,t):
    assert n>v and n%2==v%2==1
    assert phi(2*n+1)==central==phi(2*v+1)
    for scale,depth,increments,expected in (
            (1,K,[d,-2*d],[x,t,x+2]),
            (2,2*K+1,[d,0,-4*d],[y,t,t+1,y+3])):
        b,c=scale*n,scale*v
        u,w=b-1-depth,c-1-depth
        assert depth+3+len(increments)<=w<u<=2*depth+2
        assert phi(u)%4==0 and phi(w)%4==2
        assert u==scale*(n-1-K) and w==scale*(v-1-K)
        assert [(phi(b+i)-phi(c+i))//2 for i in range(len(increments))]==increments
        for j,level in enumerate(expected):
            # Exact difference modulo 2^level. Earlier terms contribute zero.
            total=sum(((phi(b+j-i)-phi(c+j-i))//2)<<(i-1)
                      for i in range(1,level+1))
            assert level<=depth+j and total%(1<<level)==1<<(level-1)
    assert d and t<min(x,y)


def family():
    n,v,K=39224606143,39224606131,15689842499
    P,r=612884471,2905526381
    assert n-v==12 and (n+1,v+1,2*n+1,2*v+1)==(64*P,4*(16*P-3),27*r,3*(9*r-8))
    primes=[n,v,P,16*P-3,r,9*r-8]
    assert all(phi(p)==p-1 for p in primes)
    check(n,v,K,6,18*(r-1),5,8,2)
    print('Gap 12 verified, levels (5,2,7) and (8,2,3,11) at gap 24.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('run without -O')
    rows=Path(__file__).with_suffix('.tsv').read_text().splitlines()[1:]
    assert len(rows)==len(set(rows))==17
    for row in rows:
        check(*map(int,row.split()))
    print('Verified all 17 strict pairs at both scales.')
    family()
